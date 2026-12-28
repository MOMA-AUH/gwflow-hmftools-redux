import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template
from gwflow_genomics import CramSample

from .inputs import ReduxReference
from .resources import job_budget

_PREFIX = "/opt/conda/envs/runtime"


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _command(name, cores, heap_mib, sites):
    run = ["micromamba", "run", "-p", _PREFIX]
    # Track the checks alongside the tool arguments so changes invalidate reuse.
    checks = files(__package__).joinpath("preflight.py").read_text()
    preflight = shlex.join([*run, "python", "-Ic", checks, name])
    process = shlex.join([
        *run, "redux", f"-Xmx{heap_mib}m",
        "-sample", name, "-input_bam", "input.cram",
        "-ref_genome", "reference.fa", "-ref_genome_version", "38",
        "-bamtool", f"{_PREFIX}/bin/samtools", "-sequencing_type", "ILLUMINA",
        "-form_consensus",
        *(["-ref_genome_msi_file", sites] if sites else ["-bqr_disable"]), "-skip_unmapping",
        "-threads", str(cores), "-output_dir", "./",
    ])
    return f"{preflight} && {process}"


@task_template
def redux(*, sample: CramSample, reference: ReduxReference, resources: Mapping,
          msi_jitter_sites: str | Path | None = None, image: str | Path | None = None) -> Task:
    """Mark duplicates and generate consensus reads for one Illumina CRAM."""
    if not isinstance(sample, CramSample) or not isinstance(reference, ReduxReference):
        raise TypeError("Expected a CramSample and a ReduxReference")
    options, heap_mib = job_budget(resources)
    name = sample.sample_name
    outputs = {
        "bam": f"{name}.redux.bam",
        "bai": f"{name}.redux.bam.bai",
        "duplicate_frequency": f"{name}.redux.duplicate_freq.tsv",
    }
    sites = None
    if msi_jitter_sites is not None:
        if not isinstance(msi_jitter_sites, (str, Path)) or not Path(msi_jitter_sites).name:
            raise ValueError("msi_jitter_sites requires a file path")
        sites = "sites.tsv.gz" if str(msi_jitter_sites).endswith(".gz") else "sites.tsv"
        outputs.update(bqr=f"{name}.redux.bqr.tsv", jitter_params=f"{name}.redux.jitter_params.tsv",
                       ms_table=f"{name}.redux.ms_table.tsv.gz")
    for key, filename in outputs.items():
        if len(filename.encode()) > 255:
            raise ValueError(f"{key} filename exceeds 255 bytes: {filename!r}")
    staged = {
        "input.cram": sample.cram,
        "input.cram.crai": sample.crai,
        "reference.fa": reference.fasta,
        "reference.fa.fai": reference.fai,
        "reference.dict": reference.sequence_dict,
    }
    if sites:
        staged[sites] = msi_jitter_sites
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=list(outputs.values()), image=_image(image), **options)
    target << _command(name, options["cores"], heap_mib, sites)
    for key, filename in outputs.items():
        task.retain(key, source=target.output(filename), path=filename)
    return task
