# Description

This is a library for estimating decoding probabilities from a **query nucleotide sequence** based on a set of **reference amino acid kmers**.

The library is written in C and is meant to be used via the provided Python wrapper. The full list of functions and their descriptions can be found in **kaci.h**

# Installation

The library can be built on Linux (or WSL).

1. Install the dependencies for the library:
```
sudo apt update
sudo apt install build-essential
sudo apt install zlib1g-dev
```

2. Clone this repo.
```
git clone https://github.com/artmeln/lib-kaci.git
```

3. Install python dependencies (these are used only by the tests and examples, not by the library itself):
```
pip install -r requirements.txt
```

4. Build the library:
```
cd src
make libkaci
cd ..
```

# Getting started

The best way to start is to run the provided examples (both examples will take a few seconds to execute). First build a reference:

```
cd examples
python3 build_reference.py
```

To process queries run:

```
mkdir results
wget -P genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz
python3 process_query.py
```

This will produce typical KACI output files for the downloaded genome in **results** directory.

You should look at these examples to familarize yourself with the inputs that control KACI. 

## Inputs

The following inputs should be given to the library:

* amino acid kmer length

* translation table - a string of single letter amino acid decodings for the 64 possible codons. The order of decodings in the table is based on the ascending ordering of codons where T<C<A<G. The translation table for the standard genetic code is `FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG`

* maximum query count - how many times an amino acid kmer that is found repeatedly in the query and matches a reference kmer will be used in estimating decoding probabilities

* the name of the file containing query nucleotide sequences in fasta format (*.fna or *.fna.gz) OR a list of such file names when working in the batch mode

* the name of the file containing the reference kmers (the format of this file is described below)

If the reference file is not available, it should be constructed first. The library settings that influence this process are

* maximum allowed count for any single amino acid in a family reference kmer

* minimum allowed number of proteins in a family

* minimum allowed link number - the number of kmers in one family that are linked by a single amino acid substitution at a specific position

* name of the file containing representative sequences of protein domains for all available protein families in fasta format. One example of such file is **Pfam-A.fasta.gz** which accompanies releases of Pfam domain database.

## Outputs

* a json file containing the decoding probabilities for every codon and the number of times each codon contributed to the decoding probability calculation

* optionally a csv file listing all query kmers that contributed to the calculation

## Tests

If you make modifications to the library, you may want to check that everything is still working as expected. To run the tests:

1. Download genomes from NCBI:
```
wget -P test/genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz
wget -P test/genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/001/661/245/GCA_001661245.1_Pacta1_2/GCA_001661245.1_Pacta1_2_genomic.fna.gz
wget -P test/genomes/ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/182/965/GCF_000182965.3_ASM18296v3/GCF_000182965.3_ASM18296v3_genomic.fna.gz
```

2. Run the tests:
```
python3 tests.py
```
**Note:** the last test needs [seqkit](https://bioinf.shenwei.me/seqkit/)


# Command-line driver (kaci_run.py)
`src/kaci_run.py` runs KACI on genomes from the command line or from Python. It needs only the Python standard library and does not change the C library: its output is the JSON written by `process_query`, identical to that of the batch mode. It also checks for errors, which the C library only prints or does not catch:
* it checks that the binary reference file is well formed before loading it, and takes the k-mer size from it;
* it declares the C functions' argument types and checks their return codes;
* it checks that each genome is a readable FASTA file (gzipped or not);
* it names each output after the path you give, not after the input's file name (two `genome.fna` from different directories would otherwise overwrite each other), and is not limited by the 256-character path buffers;
* it reports, by name, each genome for which no valid output was written, and exits with status 1;
* it processes genomes in parallel threads that share one loaded reference;
* it reads the genetic code from a result with the thresholds of `examples/2_evaluate_results.py`.

Build the library (`make libkaci` or `python3 src/kaci_run.py build`), then:
```
python3 src/kaci_run.py check-ref examples/ref/ref_k11_link20/ref.bin
python3 src/kaci_run.py run --ref examples/ref/ref_k11_link20/ref.bin --threads 8 \
    genomes/a.fna.gz results/a.json  genomes/b.fna results/b.json
python3 src/kaci_run.py summary results/*.json
```
Genome and output paths come in pairs; a file of tab-separated pairs can be given with `--pairs`. By default the query uses the translation table of `examples/1_batch_process_genomes.py`, where stop codons are read as placeholder amino acids, so that k-mers span stop codons and those codons get decoding probabilities too; `--table` sets another. `--kmers` also writes the table of contributing k-mers.

Optionally, `filter-ref` writes a copy of the reference without the k-mers of some families: those whose genes may follow another code than the genome's. In metagenome-assembled genomes in particular, a contaminating mitochondrial contig reads TGA as W, and can be enough to call TGA as W for the whole bin. [Codetta](https://github.com/kshulgina/codetta) leaves out such families by default and lists them by name in its `resources/` directory (mitochondrial, transposon, viral, selenocysteine and pyrrolysine proteins):
```
python3 src/kaci_run.py filter-ref --ref examples/ref/ref_k11_link20/ref.bin \
    --families examples/ref/ref_k11_link20/families.txt \
    --exclude codetta/resources/{mito,transposon,viral,selenocysteine,pyrrolysine}_pfams.txt codetta/resources/bad_pfams.txt \
    --out ref_filtered.bin
```

From Python:
```
from src.kaci_run import Kaci, load_result, summarize
with Kaci('src/libkaci.so', 'examples/ref/ref_k11_link20/ref.bin') as k:
    failures = k.run({'results/a.json': 'genomes/a.fna.gz'}, threads=8)   # {} if all succeeded
print(summarize(load_result('results/a.json')))   # code, TGA call and evidence, other reassigned codons
```
The library keeps its state in global variables, so only one `Kaci` can be open per process at a time. The published reference (k=11, 154 million k-mers) takes about 40 s to load and needs 15 GB of memory, so process genomes in batches: after loading, a bacterial genome takes about 30 s of CPU time. To test the driver: `pytest test_kaci_run.py`, which needs a C compiler and zlib but no downloads.

# Acknowledgments
This project was made possible by a [very fast hash table C library](https://github.com/attractivechaos/khashl)

In addition, it utilizes a C implementation of [logaddexp](https://github.com/horta/logaddexp)


# Citation

Artem V Melnykov. "New genetic codes in bacteria and archaea identified with a fast k-mer based algorithm" [(preprint)](https://www.biorxiv.org/cgi/content/short/2026.04.02.715157v1)

If you want to reproduce results from this paper, follow these steps:

1. Make sure you are running on a machine with at least 16 GB of available memory and at least 30 GB hard drive.

2. Build the library as described above.

3. Make sure that your `examples` directory has the following structure
```
examples/
 ├── genomes/
 ├── ref/
 └── results/
```

4. Download the [reference](https://zenodo.org/records/19318166), unzip it and place into `examples/ref/`:
```
cd examples
wget -P ref/ https://zenodo.org/records/19318166/files/ref_k11_link20.tar.gz
tar -xvzf ref/ref_k11_link20.tar.gz -C ref/
```

5. Download genomes of interest and place them into `examples/genomes/` (you don't have to unzip them).

6. To process all files located in `examples/genomes/` use `1_batch_process_genomes.py` (you may want to edit this file and change the number of threads to be used). There will be an initial delay of a couple of minutes while the reference is being loaded, after that you should start seeing output files as they are written to the hard drive. 
```
python3 1_batch_process_genomes.py
```

7. To extract the inferrences for all files located in `examples/results` and save them as `summary_genomic.csv` run:
```
python3 2_evaluate_results.py
```

