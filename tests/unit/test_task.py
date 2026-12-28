import json
import shlex
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import gwflow_genomics
from gwflow import Task, Workflow, task_template

from gwflow_hmftools_redux import CramSample, ReduxReference, redux

BUDGET = {"cores": 2, "memory": "8g", "walltime": "01:00:00"}
REF = ReduxReference("genome.fa", "indexes/ref.fai", "ref.dict", 38)


def build(name="A.01-x_2", resources=BUDGET, image="/test.sif"):
    return redux(sample=CramSample(name, "reads file", "indexes/other"),
                 reference=REF, resources=resources, image=image)


@task_template
def mapping():
    task = Task(inputs=[])
    target = task.target("map", inputs=[], outputs=["reads", "index"])
    target << "touch reads index"
    task.retain("cram", source=target.output("reads"), path="reads")
    task.retain("crai", source=target.output("index"), path="index")
    return task


class ReduxTests(unittest.TestCase):
    def test_calibration(self):
        task = redux(sample=CramSample("Case", "reads", "index"), reference=REF, resources=BUDGET,
                     image="/test.sif", msi_jitter_sites="panel.tsv.gz")
        target = task.targets["process"]
        self.assertIn("-ref_genome_msi_file sites.tsv.gz", target.spec)
        self.assertNotIn("-bqr_disable", target.spec)
        self.assertEqual(target.stage_as["sites.tsv.gz"], "panel.tsv.gz")
        self.assertTrue({"ms_table", "bqr", "jitter_params"} <= set(task.retained))

    def test_explicit_inputs_and_retained_paths(self):
        self.assertIs(CramSample, gwflow_genomics.CramSample)
        task = build()
        self.assertEqual(list(task.targets), ["process"])
        target = task.targets["process"]
        self.assertEqual(target.stage_as, {
            "input.cram": "reads file", "input.cram.crai": "indexes/other",
            "reference.fa": "genome.fa", "reference.fa.fai": "indexes/ref.fai",
            "reference.dict": "ref.dict",
        })
        self.assertCountEqual(target.inputs, target.stage_as.values())
        self.assertCountEqual(task.inputs, target.inputs)
        expected = {"bam": "A.01-x_2.redux.bam", "bai": "A.01-x_2.redux.bam.bai",
                    "duplicate_frequency": "A.01-x_2.redux.duplicate_freq.tsv"}
        self.assertCountEqual(target.outputs, expected.values())
        self.assertEqual({k: path for k, (_, path) in task.retained.items()}, expected)

    def test_upstream_outputs(self):
        with tempfile.TemporaryDirectory() as work:
            workflow = Workflow(working_dir=work)
            upstream = workflow.task(mapping())
            sample = CramSample("Case", upstream.outputs["cram"], upstream.outputs["crai"])
            task = redux(sample=sample, reference=REF, resources=BUDGET, image="/test.sif")
            staged = task.targets["process"].stage_as
            self.assertIs(staged["input.cram"], sample.cram)
            self.assertIs(staged["input.cram.crai"], sample.crai)
            self.assertEqual(set(workflow.task(task).outputs), {"bam", "bai", "duplicate_frequency"})

    def test_reference_version_and_filenames(self):
        for version in (37, "38", 38.0, None):
            with self.subTest(version=version), self.assertRaisesRegex(ValueError, "genome_version"):
                ReduxReference("fa", "fai", "dict", version)
        with self.assertRaises(TypeError):
            ReduxReference("fa", "fai", "dict")
        build("A" * 230)
        with self.assertRaisesRegex(ValueError, "duplicate_frequency.*255"):
            build("A" * 231)

    def test_illumina_command_and_budget(self):
        budget = dict(BUDGET, queue="long", account="project")
        target = build(resources=budget).targets["process"]
        self.assertEqual(target.options, dict(budget, memory="8192m"))
        self.assertEqual(budget["memory"], "8g")
        args = shlex.split(target.spec)
        self.assertLess(args.index("python"), args.index("&&"))
        self.assertEqual(args[args.index("redux"):], [
            "redux", "-Xmx6553m", "-sample", "A.01-x_2",
            "-input_bam", "input.cram", "-ref_genome", "reference.fa", "-ref_genome_version", "38",
            "-bamtool", "/opt/conda/envs/runtime/bin/samtools", "-sequencing_type", "ILLUMINA",
            "-form_consensus", "-bqr_disable", "-skip_unmapping", "-threads", "2", "-output_dir", "./",
        ])
        self.assertEqual(target.spec, build(resources=dict(BUDGET, walltime="02:00:00")).targets["process"].spec)
        self.assertNotEqual(target.spec, build(resources=dict(BUDGET, cores=1)).targets["process"].spec)
        fractional = build(resources=dict(BUDGET, memory="1.5GiB")).targets["process"]
        self.assertIn("-Xmx1228m", fractional.spec)

    def test_reject_invalid_budgets(self):
        with self.assertRaises(TypeError):
            build(resources=None)
        for key in BUDGET:
            with self.assertRaisesRegex(ValueError, key):
                build(resources={k: v for k, v in BUDGET.items() if k != key})
        for key, value in [("cores", True), ("cores", 0), ("cores", 2.5), ("memory", "8"),
                           ("memory", "1m"), ("memory", "0.5m"), ("walltime", ""), ("account", None),
                           ("qeue", "test"), ("threads", 2), ("heap", "1g")]:
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, key):
                build(resources={**BUDGET, key: value})

    def test_image_selection(self):
        ref = "oras://ghcr.io/moma-auh/gwflow-hmftools-redux@sha256:" + "a" * 64
        with tempfile.TemporaryDirectory() as work, patch("gwflow_hmftools_redux.task.files", return_value=Path(work)):
            manifest = Path(work, "image-manifest.json")
            Path(work, "preflight.py").write_text("pass")
            manifest.write_text("{}")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image=None)
            manifest.write_text(json.dumps({"runtime": {"registry_ref": ref}}))
            self.assertEqual(str(build(image=None).targets["process"].image), ref)
            self.assertEqual(str(build().targets["process"].image), "/test.sif")
            with self.assertRaisesRegex(ValueError, "absolute"):
                build(image="relative.sif")
