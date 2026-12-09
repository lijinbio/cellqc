"""Run with python tests/test_feature_ids.py in the CellQC environment."""

import gzip
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import anndata
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from cellqc import qcutil

# Deliberately unsorted, with two separated copies of RPSA. Sorting IDs,
# sorting symbols or choosing the first symbol match changes the answer.
IDS = ["ref09", "ref02", "ref15", "ref04", "ref01"]
SYMBOLS = ["RPSA", "mt-Nd1", "HBB", "RPSA", "RPSA-1"]
CELLS = ["TTAA-1", "AATT-1", "GCGC-1"]
# Cells by features, in the exact reference order above.
CORRECTED = np.array([[1, 2, 0, 7, 3], [0, 1, 2, 5, 1], [4, 0, 2, 1, 8]])
RAW = CORRECTED + [[3, 1, 2, 0, 1], [1, 2, 3, 1, 0], [2, 1, 4, 3, 0]]


def write_10x(path, ids, cells, counts, symbols=SYMBOLS):
    """Write the v3 10x on-disk orientation, features by barcodes."""
    matrix = csc_matrix(counts.T, dtype=np.int32)
    with h5py.File(path, "w") as h5:
        h5.attrs["version"] = 2
        matrix_group = h5.create_group("matrix")
        for field in ("data", "indices", "indptr", "shape"):
            matrix_group[field] = getattr(matrix, field)
        matrix_group["barcodes"] = np.asarray(cells, dtype="S")
        features = matrix_group.create_group("features")
        for key, values in {
            "id": ids, "name": symbols, "genome": ["test"] * len(ids),
            "feature_type": ["Gene Expression"] * len(ids), "_all_tag_keys": ["genome"],
        }.items():
            features[key] = np.asarray(values, dtype="S")


class FeatureIdentity(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.config = self.work / "settings.yaml"
        self.config.write_text(
            "ambient: {method: none, compare: []}\n"
            "filterbycount: {mincount: 2, minfeature: 1, mito: 100}\n"
            "doublet: {run: [scdblfinder], decider: scdblfinder}\n"
        )
        self.samples = self.work / "samples.tsv"
        self.samples.write_text("sample\tcellranger\n")

    def sample(self, name, ids=IDS):
        directory = self.work / name
        directory.mkdir()
        with self.samples.open("a") as out:
            out.write(f"{name}\t{name}\n")
        for kind in ("filtered", "raw"):
            write_10x(directory / f"{kind}_feature_bc_matrix.h5", ids, CELLS[::-1], RAW[::-1])

    def workflow(self, targets, rules):
        env = os.environ.copy()
        env["XDG_CACHE_HOME"] = str(self.work / "cache")
        env["PYTHONPATH"] = os.pathsep.join([str(ROOT), env.get("PYTHONPATH", "")])
        # Include only the production rules under test. A full DAG may schedule
        # a caller again after filterbycount updates its input matrix.
        (self.work / "scripts").symlink_to(ROOT / "cellqc/scripts", target_is_directory=True)
        snakefile = self.work / "Snakefile"
        snakefile.write_text("".join(
            f"include: {str(ROOT / 'cellqc/rules' / (name + '.smk'))!r}\n"
            for name in ["config", "common", *rules]
        ))
        subprocess.run(
            ["snakemake", *targets, "--snakefile", str(snakefile),
             "--cores", "1", "--notemp",
             "--configfile", str(self.config), "--config", f"samplefile={self.samples}",
             f"outdir={self.work}", f"configfile={self.config}", "nowtimestr=test"],
            cwd=self.work, env=env, check=True,
        )

    def check_status(self, stage, sample, expected):
        row = pd.read_table(self.work / stage / f"{sample}_status.tsv").iloc[0]
        self.assertEqual(row.status, expected, row.message)
        return row

    def test_10x_reader_rejects_repeated_id(self):
        path = self.work / "bad.h5"
        write_10x(path, ["ref09", "ref02", "ref15", "ref09", "ref01"], CELLS, RAW)
        with self.assertRaisesRegex(ValueError, r"(?i)duplicat|repeat|unique"):
            qcutil.read_10x_counts(path)

    def test_mito_percentage_used_by_nuclear_fraction(self):
        path = self.work / "filtered.h5"
        write_10x(path, IDS, CELLS, RAW)
        data = qcutil.read_10x_counts(path)
        pct, n_mt, matched_by = qcutil.mito_percent(data)
        self.assertEqual((n_mt, matched_by), (1, "pattern"))
        np.testing.assert_allclose(pct, 100 * RAW[:, 1] / RAW.sum(axis=1), rtol=1e-6)

    def test_ambient_preserves_distinct_features_and_rejects_repeated_id(self):
        self.sample("GOOD")
        self.sample("BAD", ["ref09", "ref02", "ref15", "ref09", "ref01"])
        self.workflow(["ambient/GOOD.h5", "ambient/BAD.h5"], ["ambient"])
        self.check_status("ambient", "GOOD", "ok")
        with h5py.File(self.work / "ambient/GOOD.h5") as h5:
            m = h5["matrix"]
            self.assertEqual(m["features/id"].asstr()[:].tolist(), IDS)
            self.assertEqual(m["features/name"].asstr()[:].tolist(), SYMBOLS)
            self.assertEqual(m["barcodes"].asstr()[:].tolist(), CELLS[::-1])
            counts = csc_matrix((m["data"][:], m["indices"][:], m["indptr"][:]), shape=m["shape"][:])
            np.testing.assert_array_equal(counts.T.toarray(), RAW[::-1])
        reason = self.check_status("ambient", "BAD", "failed").message
        self.assertRegex(reason.lower(), r"duplicat|repeat|unique")
        self.assertEqual((self.work / "ambient/BAD.h5").stat().st_size, 0)

    def test_corrected_and_raw_qc_and_final_feature_order(self):
        self.sample("GOOD")
        ambient = self.work / "ambient"
        ambient.mkdir()
        # Swap the two RPSA columns as well as moving the other features. Their
        # symbol and per-cell sum cannot tell which copy owns either count.
        order = [3, 2, 4, 0, 1]
        write_10x(ambient / "GOOD.h5", [IDS[i] for i in order], CELLS,
                  CORRECTED[:, order], [SYMBOLS[i] for i in order])
        caller = self.work / "scdblfinder"
        caller.mkdir()
        for stage in [ambient, caller]:
            (stage / "GOOD_status.tsv").write_text(
                f"sample\tstep\tstatus\tmessage\nGOOD\t{stage.name}\tok\t\n"
            )
        with gzip.open(caller / "GOOD_metadata.txt.gz", "wt") as out:
            out.write("barcode\tscdblfinder_class\nTTAA-1\tSinglet\nAATT-1\tDoublet\nGCGC-1\tSinglet\n")
        self.workflow(["postproc/GOOD.h5ad"], ["filterbycount", "filterdoublet", "postproc"])
        for stage in ("filterbycount", "filterdoublet", "postproc"):
            self.check_status(stage, "GOOD", "ok")

        filtered = anndata.read_h5ad(self.work / "filterbycount/GOOD.h5ad")
        self.assertEqual(filtered.obs_names.tolist(), CELLS)
        self.assertEqual(filtered.var_names.tolist(), IDS)
        self.assertEqual(filtered.var["gene_ids"].tolist(), IDS)
        self.assertEqual(filtered.var["gene_symbol"].tolist(), SYMBOLS)
        np.testing.assert_array_equal(filtered.X.toarray(), CORRECTED)
        for name, columns in {"mt": [1], "ribo": [0, 3], "hb": [2]}.items():
            np.testing.assert_array_equal(filtered.var[name], np.isin(np.arange(len(IDS)), columns))
            for prefix, counts in [("", CORRECTED), ("raw_", RAW)]:
                pct = 100 * counts[:, columns].sum(axis=1) / counts.sum(axis=1)
                np.testing.assert_allclose(filtered.obs[f"{prefix}pct_counts_{name}"], pct, rtol=1e-6)

        result = anndata.read_h5ad(self.work / "postproc/GOOD.h5ad")
        self.assertEqual(result.obs_names.tolist(), ["GOOD_TTAA-1", "GOOD_GCGC-1"])
        self.assertEqual(result.var_names.tolist(), IDS)
        self.assertEqual(result.var["gene_ids"].tolist(), IDS)
        self.assertEqual(result.var["gene_symbol"].tolist(), SYMBOLS)
        self.assertIsNone(result.raw)
        np.testing.assert_array_equal(result.X.toarray(), CORRECTED[[0, 2]])
        exported = pd.read_table(self.work / "postproc/GOOD_var.txt.gz", index_col=0)
        self.assertEqual(exported.index.tolist(), IDS)
        self.assertEqual(exported["gene_ids"].tolist(), IDS)
        self.assertEqual(exported["gene_symbol"].tolist(), SYMBOLS)


if __name__ == "__main__":
    unittest.main()
