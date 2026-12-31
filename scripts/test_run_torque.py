"""Torque job partitioning, integrity and restart checks without a scheduler."""
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile

import run_torque as tq
import test_run_results as fixtures


class TorqueTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name) / "campaign"
        build = self.root.parent / "build"
        build.mkdir()
        for name in ("runAnisotropy", "runAssociations", "libgryphon.test"):
            f = build / name
            f.write_text(name)
            f.chmod(0o755)
        self.args = SimpleNamespace(directory=self.root, build_dir=build, seeds=3,
                                    per_job=2, checkpoint=2, cpus=16, threads=2,
                                    queue="gs-custom")
        with patch("run_torque.subprocess.run") as submit:
            tq.plan_jobs(self.args)
            submit.assert_not_called()
        self.plan = json.loads((self.root / "plan.json").read_text())

    def test_partition(self):
        job = (self.root / "jobs/job_001.cmd").read_text()
        self.assertIn("#PBS -q gs-custom", job)
        self.assertIn("#PBS -l ncpus=16", job)
        self.assertIn("worker ", job)
        self.assertEqual(list(tq.batches(self.plan, 1)), [(n, 2, 3) for n in tq.NAMES])
        with self.assertRaises(ValueError):
            list(tq.batches(self.plan, 2))
        with self.assertRaises(FileExistsError):
            tq.plan_jobs(self.args)
        plan = dict(seeds=100000, per_job=1000, checkpoint=25)
        self.assertEqual(tq.job_count(plan), 100)
        following = dict.fromkeys(tq.NAMES, 0)
        for i in range(100):
            for name, first, stop in tq.batches(plan, i):
                self.assertEqual(first, following[name])
                following[name] = stop
        self.assertEqual(set(following.values()), {100000})

    def test_verify_resume_and_detect_corruption(self):
        fake = fixtures.ResultsRunnerTests().fake_process
        with patch("run_results.subprocess.run", side_effect=fake) as run:
            tq.worker(self.root, self.plan, 1)
            self.assertEqual(run.call_count, 9)
            tq.worker(self.root, self.plan, 1)
            self.assertEqual(run.call_count, 9)
            with self.assertRaisesRegex(RuntimeError, "incomplete"):
                tq.analyse(self.root, self.plan)
            tq.worker(self.root, self.plan, 0)
            self.assertEqual(run.call_count, 27)
        self.assertEqual(tq.status(self.root, self.plan), [])
        name = "associations_mixed"
        target = self.root / "cache"
        tq.unpack_model(self.root, self.plan, name, target)
        import numpy as np
        with np.load(target / "verified.npz") as data:
            self.assertEqual(data["flux"].shape, (3, 48))
            self.assertEqual(data["population"].shape, (3, 5))
        archive = tq.archive_path(self.root, name, 2, 3)
        with zipfile.ZipFile(archive) as z:
            files = {f: z.read(f) for f in z.namelist()}
        files["flux_000002.txt"] += b"\n"
        with zipfile.ZipFile(archive, "w") as z:
            for k, v in files.items():
                z.writestr(k, v)
        with self.assertRaisesRegex(ValueError, "checksum"):
            tq.worker(self.root, self.plan, 1)

    def test_refuse_changed_binary(self):
        (self.args.build_dir / "runAssociations").write_text("different")
        with self.assertRaisesRegex(RuntimeError, "build or inputs"):
            tq.worker(self.root, self.plan, 0)

    def test_submit_once(self):
        with patch("run_torque.subprocess.check_output", side_effect=["12.host", "13.host"]) as q:
            with self.assertRaises(ValueError):
                tq.submit(self.root, self.plan, 0, 2)
            tq.submit(self.root, self.plan, 0, 0)
            tq.submit(self.root, self.plan, 0, 1)
            self.assertEqual(q.call_count, 2)
            self.assertIn("worker ", q.call_args.kwargs["input"])
            self.assertEqual((self.root / "state/job_001.id").read_text().strip(), "13.host")


if __name__ == "__main__":
    unittest.main()
