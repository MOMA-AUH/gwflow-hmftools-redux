import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_redux import CramSample, ReduxReference, redux

profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
gwf = Workflow(defaults={"cores": 1, "memory": "1g", "walltime": "00:10:00"})
sample = CramSample(sample_name="Case-01", cram="data/reads.cram", crai="indexes/reads.crai")
reference = ReduxReference(
    fasta="data/genome.fa",
    fai="indexes/genome.fai",
    sequence_dict="indexes/genome.dict",
    genome_version=38,
)
analysis = gwf.task(
    redux(sample=sample, msi_jitter_sites="data/sites.tsv", reference=reference, resources=profile["resources"],
          image=os.environ.get("WORKFLOW_SIF")),
    key="example",
    result_dir="redux",
)
