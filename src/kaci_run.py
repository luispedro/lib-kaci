"""A robust driver for kaci: run it on genomes from the command line or from
Python, with errors reported rather than printed and skipped.

Standard library only (Python 3.10+). The library itself is unchanged: the
results are those of `process_query`, the computation of kaci's batch mode.

kaci's ctypes wrapper (libkaci_wrapper.py) declares no argument types for
most functions and ignores most return codes, and the C code reports errors
in queries only by printing them (and writing no output). This driver:

- builds the library (`build`), optionally against the zlib of a given
  prefix (e.g. a conda environment) with an rpath to it, so that it loads
  from any Python;
- checks a binary reference's structure before loading it (kaci's loader
  does not check its reads, so a truncated file loads as garbage), and takes
  the k-mer size from the file rather than from a separate setting;
- declares every C signature it calls, and checks every return code;
- checks that each genome is a readable (possibly gzipped) FASTA file;
- runs each genome under a short private name in a temporary directory, so
  that kaci's 256-byte path buffers and its output naming (after the input's
  file name: two `genome.fna` would overwrite each other) do not matter,
  then moves each result to the path asked for. A genome without output is
  an error, reported by name;
- parallelises over genomes with threads that share the loaded reference
  (ctypes releases the GIL), instead of the batch mode, whose dispatcher
  busy-waits;
- validates each JSON (64 codons, 21 probabilities summing to 1, counts);
- reads the code from a result as the paper does (`summary`);
- optionally (`filter-ref`), writes a copy of the reference without some
  families, such as those Codetta leaves out by default (mitochondrial,
  mobile-element, viral, selenocysteine and pyrrolysine proteins): genes
  that may follow another code than the genome's. A mitochondrial contig in
  a bacterial bin, for instance, otherwise reads TGA as W.

The C library keeps its state (reference, settings) in globals, so one
`Kaci` can be open per process. The published reference (k=11, 154 M
k-mers) takes about 40 s to load and 15 GB of memory: process genomes in
batches.

CLI:

    python src/kaci_run.py build [--src SRC_DIR] [--out LIB.so] [--cc CC] [--prefix PREFIX]
    python src/kaci_run.py check-ref REF.bin
    python src/kaci_run.py filter-ref --ref REF.bin --families families.txt --exclude NAMES [...] --out OUT.bin
    python src/kaci_run.py run [--lib LIB.so] --ref REF.bin [--threads N] [--max-query-count N]
                               [--table TABLE] [--kmers] [--pairs FILE] [GENOME OUTPUT ...]
    python src/kaci_run.py summary OUTPUT.json [...]

The library defaults to libkaci.so beside this script (`make libkaci`, or
`build`). `run` takes genome and output paths in pairs, or from --pairs (a
file of tab-separated GENOME and OUTPUT lines); outputs must end in .json
and not be inputs. It exits 1 if any genome failed, after writing the
others. `summary` prints the inferred code and the TGA call.

Python:

    from kaci_run import Kaci, load_result, summarize
    with Kaci('src/libkaci.so', 'ref.bin') as k:
        failures = k.run({'g1.json': 'g1.fna.gz', 'g2.json': 'g2.fna'}, threads=8)
    summarize(load_result('g1.json'))
"""

import argparse
import ctypes as ct
import gzip
import json
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# Bump when anything here changes what `run` writes or `summarize` returns.
VERSION = '1'
HERE = Path(__file__).resolve().parent
DEFAULT_LIB = HERE / 'libkaci.so'

BASES = 'TCAG'
CODONS = [a + b + c for a in BASES for b in BASES for c in BASES]   # kaci's order (T<C<A<G)
STANDARD = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
# The query table kaci's paper used (examples/1_batch_process_genomes.py):
# stops read as placeholder amino acids (TAA A, TAG G, TGA S), so that k-mers
# run through them and stop codons get decoding probabilities too. Under the
# standard table, k-mers break at stops and TGA is never scored. Only the
# codons k-mers may span depend on it: the codon being decoded is a wildcard.
PAPER_TABLE = 'FFLLSSSSYYAGCCSWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
MAX_QUERY_COUNT = 2   # the paper's
AAS = 'ACDEFGHIKLMNPQRSTVWY?'   # kaci's order; '?' is its non-specific model
# The paper's calls (examples/2_evaluate_results.py): a codon is read as its
# most probable amino acid if it was counted more than MIN_N times and that
# probability exceeds MIN_P; otherwise '?'.
MIN_N = 3
MIN_P = 0.9999
TGA_TABLE = {'W': 4, 'G': 25}

N_STRLEN = 256   # kaci's path buffers (kaci.c)
_ENTRY = 8 + 8 + 2 * 20   # k-mer, family number, 20 uint16 probabilities


class KaciError(RuntimeError):
    pass


# --- building -------------------------------------------------------------

def build(src: Path, out: Path, cc: str = 'gcc', prefix: Path | None = None) -> Path:
    """Compile kaci.c (under ``src``, or its src/) into the shared library
    ``out``, as its Makefile does (-O2); with ``prefix``, against that
    prefix's zlib, with an rpath to it. Written atomically."""
    src = Path(src)
    c = src / 'kaci.c' if (src / 'kaci.c').exists() else src / 'src' / 'kaci.c'
    if not c.exists():
        raise KaciError(f'No kaci.c in {src} or {src}/src')
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + f'.tmp{os.getpid()}')
    argv = [cc, '-O2', '-g', '-Wall', '-shared', '-fPIC', '-o', str(tmp), str(c)]
    if prefix is not None:
        argv[1:1] = [f'-I{prefix}/include']
        argv += [f'-L{prefix}/lib', f'-Wl,-rpath,{prefix}/lib']
    argv += ['-lz', '-lm', '-lpthread']
    p = subprocess.run(argv, capture_output=True, text=True)
    if p.returncode != 0:
        tmp.unlink(missing_ok=True)
        raise KaciError(f'Compiling kaci failed ({" ".join(argv)}):\n{p.stderr}')
    os.replace(tmp, out)
    return out


# --- the reference --------------------------------------------------------

def check_ref(path: Path) -> tuple[int, int]:
    """Walk a binary reference (save_ref_bin's format: int k, then blocks of
    int n, n k-mers, n family numbers, n x 20 probabilities) without reading
    its data; returns (k, number of k-mers). Raises on a malformed file."""
    path = Path(path)
    size = path.stat().st_size
    with open(path, 'rb') as f:
        head = f.read(4)
        if len(head) != 4:
            raise KaciError(f'{path}: too short for a kaci reference')
        k, = struct.unpack('<i', head)
        if not 3 <= k <= 12:
            raise KaciError(f'{path}: k-mer size {k} out of range; not a kaci binary reference?')
        pos, n, first = 4, 0, None
        while pos < size:
            if size - pos < 4:
                raise KaciError(f'{path}: truncated block header at byte {pos}')
            f.seek(pos)
            block, = struct.unpack('<i', f.read(4))
            if block <= 0 or (first is not None and block > first):
                # kaci's loader sizes its buffers by the first block
                raise KaciError(f'{path}: bad block size {block} at byte {pos}')
            first = first or block
            pos += 4 + block * _ENTRY
            if pos > size:
                raise KaciError(f'{path}: truncated (block at byte {pos - 4 - block * _ENTRY} runs past the end)')
            n += block
    return k, n


def read_families(path: Path) -> dict[str, int]:
    """build_ref's family list (`families.txt`: name, number, k-mers added;
    number -1 for families skipped): {name: number}."""
    out = {}
    for line in Path(path).read_text().splitlines():
        if line.strip():
            name, number, _ = line.rsplit(',', 2)
            out[name] = int(number)
    return out


def read_names(paths) -> set[str]:
    """Family names, one per line (blank lines and '#' comments ignored), from
    one or more files, such as Codetta's resources/*_pfams.txt."""
    names = set()
    for p in paths:
        for line in Path(p).read_text().splitlines():
            line = line.split('#', 1)[0].strip()
            if line:
                names.add(line)
    return names


def filter_ref(ref: Path, families: Path, exclude: set[str], out: Path) -> dict:
    """Write a copy of the binary reference ``ref`` without the k-mers of the
    families named in ``exclude`` (names as in ``families``, the
    `families.txt` written with the reference). Use it to leave out families
    whose genes may follow another code than the genome's: mitochondrial genes
    (a mitochondrial contig in a bacterial bin reads TGA as W), mobile elements,
    viruses, selenoproteins (TGA read as selenocysteine). Blocks keep the
    input's block size, which kaci's loader requires of the first block.
    Written atomically; returns counts (k-mers kept and removed, families
    excluded, names not found in ``families``)."""
    ref, out = Path(ref), Path(out)
    k, n_in = check_ref(ref)
    fams = read_families(families)
    numbers = {fams[x] for x in exclude if x in fams and fams[x] > 0}
    missing = sorted(x for x in exclude if x not in fams)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + f'.tmp{os.getpid()}')
    kept = 0
    pend_k, pend_f, pend_p = bytearray(), bytearray(), bytearray()

    def flush(fo, n):
        nonlocal pend_k, pend_f, pend_p
        fo.write(struct.pack('<i', n))
        fo.write(pend_k[:8 * n]); fo.write(pend_f[:8 * n]); fo.write(pend_p[:40 * n])
        del pend_k[:8 * n], pend_f[:8 * n], pend_p[:40 * n]

    try:
        with open(ref, 'rb') as fi, open(tmp, 'wb') as fo:
            fo.write(fi.read(4))
            first = None
            while True:
                head = fi.read(4)
                if not head:
                    break
                block, = struct.unpack('<i', head)
                first = first or block
                keys, fam, probs = fi.read(8 * block), fi.read(8 * block), fi.read(40 * block)
                famv = memoryview(fam).cast('Q')
                drop = [i for i, f in enumerate(famv) if f in numbers] if numbers else []
                if not drop:
                    pend_k += keys; pend_f += fam; pend_p += probs
                else:
                    start = 0
                    for i in drop + [block]:
                        if i > start:
                            pend_k += keys[8 * start:8 * i]
                            pend_f += fam[8 * start:8 * i]
                            pend_p += probs[40 * start:40 * i]
                        start = i + 1
                while len(pend_f) // 8 >= first:
                    flush(fo, first)
                    kept += first
            rest = len(pend_f) // 8
            if rest:
                flush(fo, rest)
                kept += rest
        os.replace(tmp, out)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    if check_ref(out) != (k, kept):
        raise KaciError(f'{out}: filtered reference does not check')
    return {'kmers_kept': kept, 'kmers_removed': n_in - kept, 'families_excluded': len(numbers),
            'names_not_found': missing}


# --- the library ----------------------------------------------------------

_SIGNATURES = {
    # name: (restype, argtypes)
    'set_kmer_size': (ct.c_int, [ct.c_int]),
    'set_max_query_count': (ct.c_int, [ct.c_int]),
    'set_report_query_details': (None, [ct.c_int]),
    'set_verbose': (None, [ct.c_int]),
    'set_output_dir': (ct.c_int, [ct.c_char_p]),
    'set_translation_table': (None, [ct.c_char_p]),
    'load_ref_bin': (ct.c_int, [ct.c_char_p]),
    'get_ref_size': (ct.c_ulong, []),
    'process_query': (ct.c_void_p, [ct.c_char_p]),
    'free_resources': (None, []),
}

_LOAD_ERRORS = {1: 'cannot open file', 2: 'cannot read the k-mer size', 3: 'k-mer size differs from the setting'}
_open_lock = threading.Lock()
_open = False


def _short_tempdir() -> Path:
    """A new temporary directory with a path short enough for kaci's buffers."""
    for base in (tempfile.gettempdir(), '/tmp'):
        if len(base) < N_STRLEN - 64 and os.access(base, os.W_OK):
            return Path(tempfile.mkdtemp(prefix='kaci.', dir=base))
    raise KaciError('No temporary directory with a path under 190 bytes (set TMPDIR)')


def _check_fasta(path: Path) -> None:
    """Raise unless ``path`` is a readable, non-empty (possibly gzipped) FASTA
    file: kaci would only print an error, or silently score nothing."""
    if not path.is_file():
        raise KaciError(f'{path}: no such file')
    with open(path, 'rb') as f:
        gz = f.read(2) == b'\x1f\x8b'
    try:
        with (gzip.open(path, 'rb') if gz else open(path, 'rb')) as f:
            head = f.read(4096).lstrip()
    except (OSError, EOFError) as e:
        raise KaciError(f'{path}: unreadable ({e})') from e
    if not head.startswith(b'>'):
        raise KaciError(f'{path}: not a FASTA file' + (' (empty)' if not head else ''))


class Kaci:
    """The kaci library with a reference loaded. One per process (the C
    library's state is global); use as a context manager, or call close()."""

    def __init__(self, lib: Path, ref: Path, max_query_count: int = MAX_QUERY_COUNT,
                 table: str = PAPER_TABLE, verbose: bool = False):
        global _open
        if len(table) != 64 or not set(table) <= set(AAS[:-1] + '*'):
            raise KaciError(f'Translation table must be 64 characters from {AAS[:-1]}*: {table!r}')
        with _open_lock:
            if _open:
                raise KaciError('A Kaci is already open in this process (the C library has global state)')
            _open = True
        try:
            self.lib = ct.CDLL(str(Path(lib).resolve()))
            for name, (res, args) in _SIGNATURES.items():
                fn = getattr(self.lib, name)
                fn.restype, fn.argtypes = res, args
            self._libc = ct.CDLL(None)
            self.ref = Path(ref).resolve()
            k, n = check_ref(self.ref)
            self.k, self.max_query_count, self.table = k, max_query_count, table
            self.lib.set_verbose(int(verbose))
            self.lib.set_report_query_details(0)
            if self.lib.set_kmer_size(k) != 0:
                raise KaciError(f'k-mer size {k} refused')
            if self.lib.set_max_query_count(max_query_count) != 0:
                raise KaciError(f'max query count {max_query_count} refused (must be >= 1)')
            self.lib.set_translation_table(table.encode())
            t0 = time.monotonic()
            ret = self.lib.load_ref_bin(str(self.ref).encode())
            if ret != 0:
                raise KaciError(f'Loading {self.ref} failed: {_LOAD_ERRORS.get(ret, f"error {ret}")}')
            got = self.lib.get_ref_size()
            if got != n:
                raise KaciError(f'{self.ref}: loaded {got} k-mers, the file holds {n} (duplicate k-mers?)')
            self.ref_size, self.load_seconds = n, time.monotonic() - t0
        except BaseException:
            self._release()
            raise

    def _release(self):
        global _open
        lib = getattr(self, 'lib', None)
        if lib is not None:
            lib.free_resources()
            self.lib = None
        with _open_lock:
            _open = False

    def close(self):
        if getattr(self, 'lib', None) is not None:
            self._release()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def run(self, jobs: dict, threads: int = 1, kmers: bool = False) -> dict:
        """Process genomes: ``jobs`` maps each output path (JSON) to its
        genome (FASTA, gzipped or not). Writes each output atomically and, with
        ``kmers``, kaci's table of contributing k-mers beside it
        (`<output stem>.kmers.csv`; large), as soon as its genome is done.
        Returns {output: error message} for the genomes that failed (empty if
        none); the others are written."""
        if self.lib is None:
            raise KaciError('Kaci is closed')
        jobs = {Path(o): Path(g) for o, g in jobs.items()}
        _check_jobs(jobs)
        failures = {}
        for out, genome in jobs.items():
            try:
                _check_fasta(genome)
            except KaciError as e:
                failures[out] = str(e)
        todo = [(out, genome) for out, genome in jobs.items() if out not in failures]
        if not todo:
            return failures
        self.lib.set_report_query_details(int(kmers))
        work = _short_tempdir()
        try:
            if self.lib.set_output_dir(str(work).encode()) != 0:
                raise KaciError(f'{work}: path too long for kaci')
            names = {}
            for i, (out, genome) in enumerate(todo):
                name = work / f'g{i}.fna'   # kaci names its output after the input: g{i}.json
                name.symlink_to(genome.resolve())
                names[out] = name

            def one(out):
                """Process one genome; its result goes in place as soon as it
                is done, so a batch cut short keeps what it finished."""
                name = names[out]
                self.lib.process_query(str(name).encode())
                res = name.with_suffix('.json')
                if not res.exists():
                    return f'{jobs[out]}: kaci wrote no output (its error, if any, is on stdout)'
                try:
                    load_result(res)
                except KaciError as e:
                    return f'{jobs[out]}: {e}'
                if kmers:
                    _move(name.with_name(name.stem + '_kmers.csv'), out.with_suffix('.kmers.csv'))
                _move(res, out)
                return None

            with ThreadPoolExecutor(max_workers=max(1, threads)) as pool:
                for out, err in zip(names, pool.map(one, names)):
                    if err is not None:
                        failures[out] = err
            self._libc.fflush(None)   # kaci's own messages (stdout)
        finally:
            self.lib.set_report_query_details(0)
            shutil.rmtree(work, ignore_errors=True)
        return failures


def _check_jobs(jobs: dict) -> None:
    """Refuse outputs that do not end in .json, or that are also inputs: a
    mistaken argument list must not overwrite a genome or anything else."""
    inputs = {g.resolve() for g in jobs.values()}
    for out in jobs:
        if out.suffix != '.json':
            raise KaciError(f'Output {out} does not end in .json (GENOME and OUTPUT swapped or misaligned?)')
        if out.resolve() in inputs:
            raise KaciError(f'Output {out} is also an input')


def _move(src: Path, dest: Path) -> None:
    """Move ``src`` to ``dest`` atomically (copied first if across devices)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + f'.tmp{os.getpid()}')
    shutil.move(src, tmp)
    os.replace(tmp, dest)


# --- results --------------------------------------------------------------

def load_result(path: Path) -> dict:
    """kaci's JSON, validated: every codon with a probability for each of
    the 21 models (summing to 1) and its count `n_`."""
    path = Path(path)
    try:
        d = json.loads(Path(path).read_text())
    except (OSError, ValueError) as e:   # kaci writes NaN as `nan`, invalid JSON
        raise KaciError(f'{path}: unreadable kaci output ({e})') from e
    for c in CODONS:
        r = d.get(c)
        if not isinstance(r, dict) or set(r) != set(AAS) | {'n_'}:
            raise KaciError(f'{path}: codon {c} missing or malformed')
        if not isinstance(r['n_'], int) or r['n_'] < 0:
            raise KaciError(f'{path}: bad count for {c}: {r["n_"]!r}')
        s = sum(r[a] for a in AAS)
        if not math.isfinite(s) or abs(s - 1) > 1e-6:
            raise KaciError(f'{path}: probabilities for {c} sum to {s}')
    return d


def infer(result: dict, min_n: int = MIN_N, min_p: float = MIN_P) -> str:
    """The 64-codon code kaci's paper reads from a result: per codon, the most
    probable amino acid if counted more than ``min_n`` times and more probable
    than ``min_p``, else '?' (as for the non-specific model)."""
    out = []
    for c in CODONS:
        r = result[c]
        best = max(AAS, key=lambda a: r[a])   # first of ties, in kaci's order, as the paper
        out.append(best if r['n_'] > min_n and r[best] > min_p and best != '?' else '?')
    return ''.join(out)


def summarize(result: dict, min_n: int = MIN_N, min_p: float = MIN_P) -> dict:
    """The inferred code, the TGA call and its evidence, the table it implies
    (W: 4, G: 25, no call: 11) and the other codons read differently from
    the standard code (stops included)."""
    code = infer(result, min_n, min_p)
    tga = result['TGA']
    k = CODONS.index('TGA')
    call = code[k]
    other = [f'{c}:{STANDARD[i]}>{code[i]}' for i, c in enumerate(CODONS)
             if i != k and code[i] != '?' and code[i] != STANDARD[i]]
    return {'code': code, 'tga': call, 'tga_n': tga['n_'],
            'tga_p_W': tga['W'], 'tga_p_G': tga['G'], 'tga_p_nonspecific': tga['?'],
            'kaci_table': TGA_TABLE.get(call, 11 if call == '?' else None),
            'n_total': sum(result[c]['n_'] for c in CODONS),
            'other_reassigned': ','.join(other)}


# --- CLI ------------------------------------------------------------------

def _pairs(a) -> dict:
    jobs = {}
    if len(a.paths) % 2:
        raise SystemExit('GENOME and OUTPUT paths come in pairs')
    items = list(zip(a.paths[::2], a.paths[1::2]))
    if a.pairs:
        for line in Path(a.pairs).read_text().splitlines():
            if line.strip():
                g, o = line.split('\t')
                items.append((g, o))
    for g, o in items:
        if Path(o) in jobs:
            raise SystemExit(f'Output {o} given twice')
        jobs[Path(o)] = Path(g)
    if not jobs:
        raise SystemExit('No genomes given')
    _check_jobs(jobs)
    return jobs


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest='cmd', required=True)
    b = sub.add_parser('build', help='compile the library')
    b.add_argument('--src', type=Path, default=HERE, help='directory of kaci.c (default: this script\'s)')
    b.add_argument('--out', type=Path, default=DEFAULT_LIB, help=f'default: {DEFAULT_LIB.name} beside this script')
    b.add_argument('--cc', default=os.environ.get('CC') or 'gcc')
    b.add_argument('--prefix', type=Path, help='compile against this prefix\'s zlib (e.g. $CONDA_PREFIX)')
    c = sub.add_parser('check-ref', help='check a binary reference')
    c.add_argument('ref', type=Path)
    fr = sub.add_parser('filter-ref', help='copy a reference without some families')
    fr.add_argument('--ref', type=Path, required=True)
    fr.add_argument('--families', type=Path, required=True, help="the reference's families.txt")
    fr.add_argument('--exclude', type=Path, nargs='+', required=True,
                    help='files of family names to leave out, one per line')
    fr.add_argument('--out', type=Path, required=True)
    r = sub.add_parser('run', help='process genomes')
    r.add_argument('--lib', type=Path, default=DEFAULT_LIB, help=f'default: {DEFAULT_LIB.name} beside this script')
    r.add_argument('--ref', type=Path, required=True)
    r.add_argument('--threads', type=int, default=1)
    r.add_argument('--max-query-count', type=int, default=MAX_QUERY_COUNT)
    r.add_argument('--table', default=PAPER_TABLE, help='query translation table (default: the paper\'s)')
    r.add_argument('--kmers', action='store_true', help='also write the contributing k-mers (large)')
    r.add_argument('--pairs', type=Path, help='file of tab-separated GENOME and OUTPUT lines')
    r.add_argument('paths', nargs='*', metavar='GENOME OUTPUT')
    s = sub.add_parser('summary', help='print the inferred code of results')
    s.add_argument('--min-n', type=int, default=MIN_N)
    s.add_argument('--min-p', type=float, default=MIN_P)
    s.add_argument('results', type=Path, nargs='+')
    a = p.parse_args(argv)

    try:
        if a.cmd == 'build':
            print(build(a.src, a.out, a.cc, a.prefix))
        elif a.cmd == 'check-ref':
            k, n = check_ref(a.ref)
            print(f'k={k}\tkmers={n}')
        elif a.cmd == 'filter-ref':
            r = filter_ref(a.ref, a.families, read_names(a.exclude), a.out)
            print(f"kept {r['kmers_kept']} k-mers, removed {r['kmers_removed']} of {r['families_excluded']} families")
            if r['names_not_found']:
                print(f"{len(r['names_not_found'])} names not in {a.families}: {' '.join(r['names_not_found'])}",
                      file=sys.stderr)
        elif a.cmd == 'run':
            jobs = _pairs(a)
            t0 = time.monotonic()
            with Kaci(a.lib, a.ref, a.max_query_count, a.table) as k:
                print(f'kaci: loaded {k.ref_size} {k.k}-mers in {k.load_seconds:.0f} s', file=sys.stderr, flush=True)
                t1 = time.monotonic()
                failures = k.run(jobs, threads=a.threads, kmers=a.kmers)
            print(f'kaci: {len(jobs) - len(failures)}/{len(jobs)} genomes in {time.monotonic() - t1:.0f} s '
                  f'({time.monotonic() - t0:.0f} s in all)', file=sys.stderr)
            for out, msg in failures.items():
                print(f'kaci: FAILED {out}: {msg}', file=sys.stderr)
            return 1 if failures else 0
        elif a.cmd == 'summary':
            keys = ['tga', 'kaci_table', 'tga_n', 'tga_p_W', 'tga_p_G', 'n_total', 'other_reassigned', 'code']
            print('\t'.join(['file', *keys]))
            for f in a.results:
                d = summarize(load_result(f), a.min_n, a.min_p)
                print('\t'.join([str(f), *(str(d[k]) for k in keys)]))
    except KaciError as e:
        print(f'kaci: {e}', file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
