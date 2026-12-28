# gwflow-hmftools-redux

Pass GRCh38 microsatellite sites as msi_jitter_sites to enable base quality recalibration and retain bqr, jitter_params, and ms_table alongside the alignment.

Run [HMFtools REDUX 2.0.7](https://github.com/hartwigmedical/hmftools/releases/tag/redux-v2.0.7)
on one indexed Illumina CRAM. The Task marks duplicates, generates consensus
reads, and skips unmapping. Omit the microsatellite sites file to disable
calibration. Pass an HMF sites TSV or TSV.gz for calibrated calls.

## Install for a workflow

Use the Conda command in the release notes once published. This package
requires Python 3.12, gwflow 1.2.1 or later in the 1.x series, and exactly
`gwflow-genomics=0.1.0=py_0`. It re-exports the shared `CramSample` class.

Release builds select a digest-pinned Apptainer image. Set `GWFLOW_IMAGE_CACHE`
to an absolute directory shared by the submission host and workers if needed.
Development builds require an absolute local SIF path in `image=`.

```python
from gwflow import Workflow
from gwflow_hmftools_redux import CramSample, ReduxReference, redux

gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
sample = CramSample(sample_name="Case-01", cram="data/reads.cram", crai="indexes/reads.crai")
reference = ReduxReference(
    fasta="data/genome.fa",
    fai="indexes/genome.fai",
    sequence_dict="indexes/genome.dict",
    genome_version=38,
)
analysis = gwf.task(
    redux(
        sample=sample,
        reference=reference,
        resources={"cores": 2, "memory": "8g", "walltime": "01:00:00"},
        image="/shared/dev/redux.sif",
    ),
    key="example",
)
```

The example budget illustrates the interface. Size jobs for your data and site.
Pass `queue` and `account` in the same mapping for Slurm if needed. Other fields
are rejected. REDUX uses the requested core count for `-threads`. Specify
memory with binary units such as `8g` or `8192MiB` in whole MiB. The Java
heap gets 80% rounded down to whole MiB, giving `-Xmx6553m` for 8 GiB.
The remaining memory accommodates native allocations and Samtools.
Preparation and completion use separate gwflow settings.

## Input requirements

Provide coordinate-sorted CRAM with **stored NM tags on mapped records**
and its CRAI. Samtools can store the tags with `store_nm=1` during CRAM
encoding. The Task does not scan records for them. Supply the matching
GRCh38 FASTA, FAI, and sequence dictionary, including for a partial reference.

Paths and named upstream outputs such as `mapping.outputs["cram"]` can
be used directly. gwflow stages the five files as `input.cram`,
`input.cram.crai`, `reference.fa`, `reference.fa.fai`, and `reference.dict`.
The original files can have independent names and locations.

Before launching Java, the job reads the dictionary and CRAM header. It
rejects unprefixed human chromosome names such as `21` and `MT` in the
dictionary. Each CRAM contig must exist in the dictionary by exact name,
with matching length and matching M5 checksums when both supply them.
Additional reference contigs are allowed. The caller is responsible for
matching the actual FASTA and its companion files to the CRAM.

At least one read group is required. Every read group's SM must equal the
supplied sample name, including case. The shared sample class requires a
full match against `[A-Za-z0-9][A-Za-z0-9._-]*`. REDUX checks the complete
output filenames against a 255-byte limit during Workflow construction.

## Retained outputs

| Task handle | File for the example |
| --- | --- |
| `analysis.outputs["bam"]` | `Case-01.redux.bam` |
| `analysis.outputs["bai"]` | `Case-01.redux.bam.bai` |
| `analysis.outputs["duplicate_frequency"]` | `Case-01.redux.duplicate_freq.tsv` |

Completion requires a successful command and all declared files.
Only the synthetic integration test checks the output contents.

## Test a checkout

Use x86-64 Linux, Python 3.12, native Apptainer, and Conda with conda-build.
The [Linux lock](images/runtime/envs/runtime/conda-linux-64.lock) pins
`bioconda::hmftools-redux=2.0.7=hdfd78af_1`, OpenJDK 17.0.18, Samtools 1.25,
Python, and their dependencies by SHA-256. The Task uses the Bioconda
`redux` launcher to pass the heap limit to Java.

The [image test](images/runtime/Apptainer.def) checks the REDUX version
and loads the R libraries used by the bundled plotting scripts. The
[environment](images/runtime/envs/runtime/environment.yml) adds `r-gridextra`
explicitly for the MSI script. The Task leaves plotting disabled.

Until the shared package is published, build it from the pinned source in
a temporary local channel. From the repository root, run the following
commands in a fresh shell with the build tools active.

```bash
scratch=$(mktemp -d)
git clone https://github.com/MOMA-AUH/gwflow-genomics.git "$scratch/genomics"
git -C "$scratch/genomics" checkout --detach be9ec31043b41d011f349e49ae1fc261c0c373dc
export GWFLOW_LOCAL_CHANNEL="$scratch/shared"
bash "$scratch/genomics/scripts/build-package.sh" "$GWFLOW_LOCAL_CHANNEL/noarch"
conda index "$GWFLOW_LOCAL_CHANNEL"
python scripts/runtime_image.py ci "$scratch/image"
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/image/runtime.sif" "$scratch/test" 1.2.1
```

The test generates a synthetic CRAM from [three read pairs](example/prepare.py),
runs the [example Workflow](example/workflow.py), checks the indexed BAM
and frequency table, cleans disposable work, and verifies reuse. Changing
the core count triggers a new computation. The example uses `WORKFLOW_SIF`
to supply the absolute image path for local builds.

With gwflow and the pinned shared package installed, run the unit tests with
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
See [the release guide](docs/releasing.md) for publication checks.
