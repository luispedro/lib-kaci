import gzip
import json
import os
import shutil
import struct
import subprocess
import sys
from pathlib import Path

import pytest

from src import kaci_run
from src.kaci_run import AAS, CODONS, KaciError

RUNNER = Path(kaci_run.__file__)


def _result(calls: dict[str, tuple[str, float, int]] | None = None) -> dict:
    """A kaci JSON as a dict: every codon read as the standard code's amino
    acid (stops as the non-specific model) with p=1 and n=100, except
    ``calls`` ({codon: (aa, p, n)}; the rest of p spread over '?')."""
    out = {'version': '0.0.1', 'timestamp': 0.0}
    for i, c in enumerate(CODONS):
        aa, p, n = (calls or {}).get(c, (kaci_run.STANDARD[i].replace('*', '?'), 1.0, 100))
        r = {a: 0.0 for a in AAS}
        r[aa] += p
        r['?'] += 1 - p
        r['n_'] = n
        out[c] = r
    return out


def test_codons():
    assert len(CODONS) == 64 and CODONS[14] == 'TGA'
    assert kaci_run.STANDARD[CODONS.index('TGA')] == '*'
    # the paper's query table differs from the standard only at the stops
    diff = [c for i, c in enumerate(CODONS) if kaci_run.PAPER_TABLE[i] != kaci_run.STANDARD[i]]
    assert diff == ['TAA', 'TAG', 'TGA']


def test_summarize_tables():
    s = kaci_run.summarize(_result())
    assert s['tga'] == '?' and s['kaci_table'] == 11 and s['other_reassigned'] == ''
    assert s['code'] == kaci_run.STANDARD.replace('*', '?')
    assert kaci_run.summarize(_result({'TGA': ('W', 1.0, 50)}))['kaci_table'] == 4
    assert kaci_run.summarize(_result({'TGA': ('G', 1.0, 50)}))['kaci_table'] == 25
    assert kaci_run.summarize(_result({'TGA': ('C', 1.0, 50)}))['kaci_table'] is None


def test_summarize_thresholds():
    # too few counts, or not confident enough: no call
    assert kaci_run.summarize(_result({'TGA': ('W', 1.0, 3)}))['tga'] == '?'
    assert kaci_run.summarize(_result({'TGA': ('W', 1.0, 4)}))['tga'] == 'W'
    assert kaci_run.summarize(_result({'TGA': ('W', 0.999, 50)}))['tga'] == '?'
    assert kaci_run.summarize(_result({'TGA': ('W', 0.999, 50)}), min_p=0.99)['tga'] == 'W'


def test_summarize_other():
    s = kaci_run.summarize(_result({'TAG': ('Q', 1.0, 20), 'AGA': ('K', 1.0, 20), 'CTG': ('L', 0.5, 20)}))
    assert s['other_reassigned'] == 'TAG:*>Q,AGA:R>K'
    assert s['code'][CODONS.index('CTG')] == '?'


def test_load_result(tmp_path):
    p = tmp_path / 'r.json'
    p.write_text(json.dumps(_result()))
    assert kaci_run.load_result(p)['TGG']['W'] == 1.0
    bad = _result()
    bad['TGG']['W'] = 0.5
    p.write_text(json.dumps(bad))
    with pytest.raises(KaciError, match='sum to'):
        kaci_run.load_result(p)
    bad = _result()
    del bad['GGG']
    p.write_text(json.dumps(bad))
    with pytest.raises(KaciError, match='GGG'):
        kaci_run.load_result(p)
    p.write_text(json.dumps(_result()).replace('1.0', 'nan', 1))   # as kaci's printf writes NaN
    with pytest.raises(KaciError, match='unreadable'):
        kaci_run.load_result(p)


def test_check_jobs(tmp_path):
    g = tmp_path / 'genome.fna'
    with pytest.raises(KaciError, match='end in .json'):
        kaci_run._check_jobs({tmp_path / 'genome.fna.sha256': g})
    with pytest.raises(KaciError, match='also an input'):
        kaci_run._check_jobs({tmp_path / 'a.json': tmp_path / 'b.json', tmp_path / 'b.json': g})
    kaci_run._check_jobs({tmp_path / 'a.json': g})


def _kmer(s: str) -> int:
    """kaci's encoding: 5 bits per residue (index in AAS; '?' 20), first residue highest."""
    v = 0
    for ch in s:
        v = v << 5 | AAS.index(ch)
    return v


def _write_ref(path: Path, k: int, entries: dict[str, tuple[int, dict[str, float]]], block: int = 2) -> None:
    """save_ref_bin's format; entries {k-mer: (family, {aa: -log p})}, others
    at kaci's maximum (9.99999)."""
    items = list(entries.items())
    with open(path, 'wb') as f:
        f.write(struct.pack('<i', k))
        for i in range(0, len(items), block):
            chunk = items[i:i + block]
            f.write(struct.pack('<i', len(chunk)))
            f.write(struct.pack(f'<{len(chunk)}Q', *(_kmer(km) for km, _ in chunk)))
            f.write(struct.pack(f'<{len(chunk)}Q', *(fam for _, (fam, _) in chunk)))
            for _, (_, nlp) in chunk:
                q = [round(min(nlp.get(a, 9.99999), 9.99999) / 9.99999 * 65535) for a in AAS[:-1]]
                f.write(struct.pack('<20H', *q))


FLANKS = {'K': 'AAA', 'A': 'GCT', 'D': 'GAT', 'E': 'GAA'}


def _toy_ref(path: Path) -> None:
    # 3-mers F?L: the middle residue is W
    _write_ref(path, 3, {f'{f}?L': (n + 1, {'W': 0.0}) for n, f in enumerate(FLANKS)})


def _toy_families(path: Path) -> None:
    path.write_text(''.join(f'F{f},{n + 1},3\n' for n, f in enumerate(FLANKS)) + 'Skipped,-1,0\n')


def test_filter_ref(tmp_path):
    ref = tmp_path / 'ref.bin'
    _write_ref(ref, 3, {f'{f}?L': (n + 1, {'W': 0.0}) for n, f in enumerate(FLANKS)}, block=3)
    _toy_families(tmp_path / 'families.txt')
    assert kaci_run.read_families(tmp_path / 'families.txt')['FA'] == 2
    # nothing excluded: same bytes
    r = kaci_run.filter_ref(ref, tmp_path / 'families.txt', set(), tmp_path / 'same.bin')
    assert r['kmers_removed'] == 0 and (tmp_path / 'same.bin').read_bytes() == ref.read_bytes()
    # one family of the first block: blocks re-cut to the input's size (3, then 0 left)
    (tmp_path / 'x.txt').write_text('# comment\nFA\n\nNotThere\nSkipped\n')
    names = kaci_run.read_names([tmp_path / 'x.txt'])
    assert names == {'FA', 'NotThere', 'Skipped'}
    r = kaci_run.filter_ref(ref, tmp_path / 'families.txt', names, tmp_path / 'f.bin')
    assert r == {'kmers_kept': 3, 'kmers_removed': 1, 'families_excluded': 1, 'names_not_found': ['NotThere']}
    assert kaci_run.check_ref(tmp_path / 'f.bin') == (3, 3)
    raw = (tmp_path / 'f.bin').read_bytes()
    assert struct.unpack('<i', raw[4:8])[0] == 3 and len(raw) == 8 + 3 * (8 + 8 + 40)
    keys = struct.unpack('<3Q', raw[8:32])
    assert keys == tuple(_kmer(f'{f}?L') for f in 'KDE')


def test_check_ref(tmp_path):
    p = tmp_path / 'ref.bin'
    _toy_ref(p)
    assert kaci_run.check_ref(p) == (3, 4)
    data = p.read_bytes()
    (tmp_path / 'short.bin').write_bytes(data[:-1])
    with pytest.raises(KaciError, match='truncated'):
        kaci_run.check_ref(tmp_path / 'short.bin')
    (tmp_path / 'k.bin').write_bytes(struct.pack('<i', 40) + data[4:])
    with pytest.raises(KaciError, match='out of range'):
        kaci_run.check_ref(tmp_path / 'k.bin')
    _write_ref(tmp_path / 'grow.bin', 3, {'K?L': (1, {}), 'A?L': (1, {}), 'D?L': (1, {})}, block=1)
    raw = (tmp_path / 'grow.bin').read_bytes()   # make the second block larger than the first
    entry = 8 + 8 + 40
    (tmp_path / 'grow.bin').write_bytes(raw[:4 + 4 + entry] + struct.pack('<i', 2) + raw[4 + 4 + entry + 4:])
    with pytest.raises(KaciError, match='block size'):
        kaci_run.check_ref(tmp_path / 'grow.bin')


@pytest.fixture(scope='module')
def toy(tmp_path_factory):
    """The library, built from src/ ($CC or gcc; against $CONDA_PREFIX's zlib
    when set), a toy reference and genomes."""
    cc = os.environ.get('CC') or 'gcc'
    if shutil.which(cc) is None:
        pytest.skip(f'No C compiler ({cc})')
    prefix = os.environ.get('CONDA_PREFIX')
    d = tmp_path_factory.mktemp('kaci')
    lib = kaci_run.build(kaci_run.HERE, d / 'libkaci.so', cc=cc, prefix=Path(prefix) if prefix else None)
    _toy_ref(d / 'ref.bin')
    # each flank F, then TGA, CTG (L), three times: k-mers F S L under the
    # paper's table (TGA read as S); F?L matches, at most twice (max query count)
    orf = ''.join(codon + 'TGACTG' for codon in FLANKS.values()) * 3
    (d / 'g.fna').write_text(f'>c1\n{orf}\n>c2\nNNNN\n')
    with open(d / 'g.fna', 'rb') as fin, gzip.open(d / 'g.fna.gz', 'wb') as fout:
        shutil.copyfileobj(fin, fout)
    (d / 'notfasta.fna').write_text('hello\n')
    return Path(sys.executable), lib, d


def test_run_cli(toy):
    python, lib, d = toy
    p = subprocess.run([str(python), '-I', str(RUNNER), 'run', '--lib', str(lib), '--ref', str(d / 'ref.bin'),
                        '--threads', '3',
                        str(d / 'g.fna'), str(d / 'out' / 'a.json'),
                        str(d / 'g.fna.gz'), str(d / 'out' / 'b.json'),
                        str(d / 'notfasta.fna'), str(d / 'out' / 'c.json'),
                        str(d / 'missing.fna'), str(d / 'out' / 'd.json')],
                       capture_output=True, text=True)
    assert p.returncode == 1
    assert 'FAILED' in p.stderr and 'not a FASTA file' in p.stderr and 'no such file' in p.stderr
    a = kaci_run.load_result(d / 'out' / 'a.json')
    b = kaci_run.load_result(d / 'out' / 'b.json')
    assert not (d / 'out' / 'c.json').exists() and not (d / 'out' / 'd.json').exists()
    assert {c: a[c] for c in CODONS} == {c: b[c] for c in CODONS}   # gzipped or not
    assert a['TGA']['n_'] == 2 * len(FLANKS)
    assert a['inputTranslationTable'] == kaci_run.PAPER_TABLE and a['maxQueryCount'] == '2'
    # the standard table breaks k-mers at TGA: it is never scored
    p = subprocess.run([str(python), '-I', str(RUNNER), 'run', '--lib', str(lib), '--ref', str(d / 'ref.bin'),
                        '--table', kaci_run.STANDARD, '--max-query-count', '5',
                        str(d / 'g.fna'), str(d / 'out' / 'std.json')], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    assert kaci_run.load_result(d / 'out' / 'std.json')['TGA']['n_'] == 0


def test_run_threads_and_count(toy):
    python, lib, d = toy
    jobs = ''.join(f'{d / "g.fna"}\t{d / "many" / f"{i}.json"}\n' for i in range(12))
    (d / 'pairs.tsv').write_text(jobs)
    p = subprocess.run([str(python), '-I', str(RUNNER), 'run', '--lib', str(lib), '--ref', str(d / 'ref.bin'),
                        '--threads', '4', '--max-query-count', '3', '--pairs', str(d / 'pairs.tsv')],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    res = [kaci_run.load_result(d / 'many' / f'{i}.json') for i in range(12)]
    assert all(r['TGA']['n_'] == 3 * len(FLANKS) for r in res)
    assert all({c: r[c] for c in CODONS} == {c: res[0][c] for c in CODONS} for r in res)


def test_one_per_process(toy, monkeypatch):
    _, lib, d = toy
    with kaci_run.Kaci(lib, d / 'ref.bin') as k:
        assert k.k == 3 and k.ref_size == 4
        with pytest.raises(KaciError, match='already open'):
            kaci_run.Kaci(lib, d / 'ref.bin')
        failures = k.run({d / 'api.json': d / 'g.fna', d / 'x.json': d / 'missing.fna'}, threads=2)
        assert list(failures) == [d / 'x.json']
    with pytest.raises(KaciError, match='closed'):
        k.run({d / 'api.json': d / 'g.fna'})
    # reopening after close works
    with kaci_run.Kaci(lib, d / 'ref.bin', max_query_count=1) as k:
        assert not k.run({d / 'api1.json': d / 'g.fna'})
    assert kaci_run.load_result(d / 'api1.json')['TGA']['n_'] == len(FLANKS)
    # a filtered reference loads and scores only the families left
    _toy_families(d / 'families.txt')
    (d / 'x.txt').write_text('FA\nFD\n')
    kaci_run.filter_ref(d / 'ref.bin', d / 'families.txt', kaci_run.read_names([d / 'x.txt']), d / 'f.bin')
    with kaci_run.Kaci(lib, d / 'f.bin') as k:
        assert k.ref_size == 2
        assert not k.run({d / 'filtered.json': d / 'g.fna'})
    assert kaci_run.load_result(d / 'filtered.json')['TGA']['n_'] == 2 * 2
    with pytest.raises(KaciError, match='Translation table'):
        kaci_run.Kaci(lib, d / 'ref.bin', table='X' * 64)
    shutil.rmtree(d / 'many', ignore_errors=True)
