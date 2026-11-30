import contextlib
import gzip
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

# Ensure the package root is importable without installation
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import ancseq  # noqa: E402
from ancseq import ancseq as ancseq_mod  # noqa: E402
from ancseq import postprocess, sequence, tree  # noqa: E402
from ancseq.params import Params  # noqa: E402


def _make_args(tmp_dir, seq_path, mode="DNA", **overrides):
    defaults = [
        "-s",
        str(seq_path),
        "-m",
        mode,
        "-o",
        str(Path(tmp_dir) / "out"),
    ]
    args = Params("ancseq").set_options(defaults)
    for k, v in overrides.items():
        setattr(args, k, v)
    return args


class TestImportAndCliParams(unittest.TestCase):
    def test_import_has_no_side_effects_and_submodules_importable(self):
        orig_argv = sys.argv
        try:
            sys.argv = ["ancseq"]
            import importlib

            reloaded = importlib.reload(ancseq_mod)
            self.assertTrue(hasattr(reloaded, "Ancseq"))
            self.assertTrue(hasattr(reloaded, "main"))
            self.assertTrue(hasattr(sequence, "sequence_to_binary"))
            self.assertTrue(hasattr(tree, "verify_tree_node_correspondence"))
            self.assertTrue(hasattr(postprocess, "merge_state_files"))
        finally:
            sys.argv = orig_argv

    def test_numeric_option_validation(self):
        with self.assertRaises(SystemExit):
            Params("ancseq").set_options(["-s", "a.fa", "-m", "DNA", "-o", "out", "-t", "0"])
        with self.assertRaises(SystemExit):
            Params("ancseq").set_options(["-s", "a.fa", "-m", "DNA", "-o", "out", "-b", "100"])
        with self.assertRaises(SystemExit):
            Params("ancseq").set_options(["-s", "a.fa", "-m", "DNA", "-o", "out", "--max-report", "0"])
        with self.assertRaises(SystemExit):
            Params("ancseq").set_options(["-s", "a.fa", "-m", "DNA", "-o", "out", "--min-prob", "1.5"])
        with self.assertRaises(SystemExit):
            Params("ancseq").set_options(["-s", "a.fa", "-m", "DNA", "-o", "out", "--min-gap-prob", "-0.1"])

        args = Params("ancseq").set_options(
            ["-s", "a.fa", "-m", "DNA", "-o", "out", "--asr-only", "-b", "100"]
        )
        self.assertTrue(args.asr_only)
        self.assertEqual(args.indel_model, "JC2")
        self.assertIsNone(args.seed)

    def test_find_iqtree_executable_skips_v1(self):
        which_map = {
            "iqtree": "/opt/bin/iqtree1",
            "iqtree3": "/opt/bin/iqtree3",
            "iqtree2": None,
        }
        ver_map = {
            "/opt/bin/iqtree1": 1,
            "/opt/bin/iqtree3": 3,
        }
        with mock.patch.object(ancseq_mod.shutil, "which", side_effect=lambda n: which_map.get(n)), \
             mock.patch.object(ancseq_mod, "_get_iqtree_major_version", side_effect=lambda p: ver_map.get(p)), \
             mock.patch.object(ancseq_mod.os.path, "realpath", side_effect=lambda p: p):
            self.assertEqual(ancseq_mod.find_iqtree_executable(), "/opt/bin/iqtree3")

        # Only v1 present -> explicit error
        with mock.patch.object(ancseq_mod.shutil, "which", side_effect=lambda n: "/opt/bin/iqtree1" if n == "iqtree" else None), \
             mock.patch.object(ancseq_mod, "_get_iqtree_major_version", return_value=1), \
             mock.patch.object(ancseq_mod.os.path, "realpath", side_effect=lambda p: p):
            with self.assertRaises(FileNotFoundError) as ctx:
                ancseq_mod.find_iqtree_executable()
            self.assertIn("1.x", str(ctx.exception))


class TestBinaryConversionAndValidation(unittest.TestCase):
    def test_sequence_to_binary_all_modes_and_unobserved_sites(self):
        # DNA: '-' -> 1, missing (upper or lower) -> '-', ACGT -> 0
        self.assertEqual(sequence.sequence_to_binary("ACGT-nNx?.", "DNA"), "00001-----")
        # AA: '*' is missing in IQ-TREE, same as X/?
        self.assertEqual(sequence.sequence_to_binary("MW-xX*?", "AA"), "001----")
        # CODON (N1): '---' -> 1, partial gap / stop codon / missing -> '-', intact sense codon -> 0
        self.assertEqual(
            sequence.sequence_to_binary("ATG---A--atnNNNTAATAGTGA", "CODON"),
            "01------",
        )
        with self.assertRaises(ValueError):
            sequence.sequence_to_binary("ATGA", "CODON")

        with tempfile.TemporaryDirectory() as td:
            bf = Path(td) / "test.binary"
            bf.write_text(">s1\n01-\n>s2\n0--\n>s3\n11-\n")
            unobs, all_miss = sequence.inspect_binary_columns(str(bf))
            # Site 2 has '1' and '-', site 3 has ONLY '-'
            self.assertEqual(unobs, {2, 3})
            self.assertEqual(all_miss, {3})
            self.assertEqual(sequence.find_unobserved_sites(str(bf)), {2, 3})

    def test_validate_alignment_fasta_comma_outgroup_and_warnings(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)

            # Valid DNA with Node\d+ warning, non-3n warning, and pipe IDs (safe in IQ-TREE)
            fa_warn = td_path / "warn.fa"
            fa_warn.write_text(">Node1\nACGT\n>sp|P123|A\nACGT\n>sp|P456|B\nAGGT\n")
            n, length, warns = sequence.validate_alignment_fasta(
                str(fa_warn), "DNA", outgroup="sp|P123|A,sp|P456|B"
            )
            self.assertEqual((n, length), (3, 4))
            self.assertTrue(any("Node1" in w for w in warns))
            self.assertTrue(any("divisible by 3" in w for w in warns))
            self.assertFalse(any("contain characters" in w for w in warns))

            # Colon in ID warns
            fa_colon = td_path / "colon.fa"
            fa_colon.write_text(">a:1\nATG\n>b\nATG\n>c\nATG\n")
            _, _, c_warns = sequence.validate_alignment_fasta(str(fa_colon), "CODON", outgroup="a:1")
            self.assertTrue(any("Outgroup ID(s)" in w for w in c_warns))

            # Stop codon in CODON input warns
            fa_stop = td_path / "stop.fa"
            fa_stop.write_text(">a\nATGTAA\n>b\nATGTGG\n>c\nATGTGA\n")
            _, _, s_warns = sequence.validate_alignment_fasta(str(fa_stop), "CODON")
            self.assertTrue(any("Stop codon(s)" in w for w in s_warns))

            # CODON mode rejects non-3n length
            with self.assertRaises(ValueError):
                sequence.validate_alignment_fasta(str(fa_warn), "CODON")

            # Duplicate ID rejected
            fa_dup = td_path / "dup.fa"
            fa_dup.write_text(">s1\nATG\n>s1\nATG\n>s2\nATG\n")
            with self.assertRaises(ValueError):
                sequence.validate_alignment_fasta(str(fa_dup), "DNA")

            # Unequal lengths rejected
            fa_len = td_path / "uneq.fa"
            fa_len.write_text(">s1\nATG\n>s2\nATGA\n>s3\nATG\n")
            with self.assertRaises(ValueError):
                sequence.validate_alignment_fasta(str(fa_len), "DNA")

            # Missing member in comma-separated outgroup rejected
            with self.assertRaises(ValueError):
                sequence.validate_alignment_fasta(str(fa_warn), "DNA", outgroup="sp|P123|A,missing")


class TestTreeVerificationAndSubprocess(unittest.TestCase):
    def test_build_tree_uses_list_args_and_no_shell(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            space_dir = td_path / "dir with spaces"
            space_dir.mkdir()
            fa = space_dir / "in seq.fa"
            fa.write_text(">sp|P123|A\nATG\n>sp|P456|B\nACG\n>sp|P789|C\nATG\n")
            out_dir = space_dir / "out (1)"
            args = _make_args(
                td,
                fa,
                mode="DNA",
                out=str(out_dir),
                outgroup="sp|P123|A; touch PWNED",
                model="JC$(touch PWNED)",
                seed=42,
            )
            runner = ancseq_mod.Ancseq(args)
            runner.iqtree_bin = "/usr/bin/iqtree"
            os.makedirs(out_dir)

            captured = {}

            def fake_run(cmd, stdout=None, stderr=None, shell=False, check=False):
                captured["cmd"] = cmd
                captured["shell"] = shell
                return subprocess.CompletedProcess(cmd, 0)

            with mock.patch.object(ancseq_mod.sbp, "run", side_effect=fake_run):
                runner.build_tree()

            self.assertFalse(captured["shell"])
            self.assertIsInstance(captured["cmd"], list)
            self.assertIn("sp|P123|A; touch PWNED", captured["cmd"])
            self.assertIn("JC$(touch PWNED)", captured["cmd"])
            self.assertIn("-seed", captured["cmd"])
            self.assertIn("42", captured["cmd"])

    def test_reconstruct_indels_prefers_10_asr_tree(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">s1\nAT-\n>s2\nATG\n>s3\nATG\n")
            args = _make_args(td, fa, mode="DNA", indel_model="GTR2+FO")
            runner = ancseq_mod.Ancseq(args)
            runner.iqtree_bin = "iqtree"
            os.makedirs(runner.out_dir_00)
            os.makedirs(runner.out_dir_10)
            tree_00 = Path(runner.out_dir_00) / "in.fa.treefile"
            tree_10 = Path(runner.out_dir_10) / "in.fa.treefile"
            tree_00.write_text("(s1:1,s2:1,s3:1)Node1;\n")
            tree_10.write_text("(s1:0.1,s2:0.2,s3:0.3)Node1;\n")

            captured = {}

            def fake_run(cmd, stdout=None, stderr=None, shell=False, check=False):
                captured["cmd"] = cmd
                return subprocess.CompletedProcess(cmd, 0)

            with mock.patch.object(ancseq_mod.sbp, "run", side_effect=fake_run):
                runner.reconstruct_indels()

            te_idx = captured["cmd"].index("-te")
            self.assertEqual(captured["cmd"][te_idx + 1], str(tree_10))
            m_idx = captured["cmd"].index("-m")
            self.assertEqual(captured["cmd"][m_idx + 1], "GTR2+FO")

    def test_verify_tree_node_correspondence_iterative_and_edge_cases(self):
        with tempfile.TemporaryDirectory() as td:
            t10 = Path(td) / "t10.treefile"
            t20 = Path(td) / "t20.treefile"

            # Same unrooted splits even with different rooting (uses iterative parser)
            t10.write_text("((A:0.1,B:0.1)Node2:0.2,C:0.3,D:0.4)Node1;\n")
            t20.write_text("((C:0.3,D:0.4)Node1:0.2,A:0.1,B:0.1)Node2;\n")
            tree.verify_tree_node_correspondence(str(t10), str(t20), expected_nodes={"Node1", "Node2"})

            # Fast path passes identical topologies with scientific notation lengths
            t20.write_text("((A:1.2e-05,B:0.1)Node2:0.2,C:0.3,D:0.4)Node1;\n")
            tree.verify_tree_node_correspondence(str(t10), str(t20), expected_nodes={"Node1", "Node2"})

            # expected_nodes mismatch rejected even when t10 == t20
            with self.assertRaises(ValueError):
                tree.verify_tree_node_correspondence(str(t10), str(t20), expected_nodes={"Node1"})

            # Swapped internal labels must fail
            t20.write_text("((A:0.1,B:0.1)Node1:0.2,C:0.3,D:0.4)Node2;\n")
            with self.assertRaises(ValueError):
                tree.verify_tree_node_correspondence(str(t10), str(t20))

            # Unlabeled internal nodes rejected
            with self.assertRaises(ValueError):
                tree.parse_newick_node_partitions("((A:0.1,B:0.1):0.2,C:0.3);\n")

            # Trailing garbage / extra ')' rejected
            with self.assertRaises(ValueError):
                tree.parse_newick_node_partitions("((A,B)Node2,C)Node1;GARBAGE")
            with self.assertRaises(ValueError):
                tree.parse_newick_node_partitions("((A,B)Node2,C)Node1);")

            # Deep 1,500-leaf caterpillar tree must NOT raise RecursionError
            n_leaves = 1500
            nwk = "L0:0.1"
            for i in range(1, n_leaves):
                nwk = f"({nwk},L{i}:0.1)Node{i}:0.1"
            nwk += ";"
            parts = tree.parse_newick_node_partitions(nwk)
            self.assertEqual(len(parts), n_leaves - 1)

    def test_check_best_model_breaks_on_first(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nA\n>b\nA\n>c\nA\n")
            args = _make_args(td, fa, mode="AA", model="MFP")
            runner = ancseq_mod.Ancseq(args)
            os.makedirs(runner.out_dir_00)
            (Path(runner.out_dir_00) / "in.fa.log").write_text(
                "Best-fit model: CPREV+G4 chosen according to BIC\n"
                "Best-fit model: JTT chosen later\n"
            )
            runner.check_best_model()
            self.assertEqual(runner.args.model, "CPREV+G4")


class TestProbabilityMergingCodonsAndSorting(unittest.TestCase):
    def test_merge_results_precision_negative_zero_and_unknown_states(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nAT-\n>b\nATG\n>c\nATG\n")
            args = _make_args(td, fa, mode="CODON", min_gap_prob=0.5)
            runner = ancseq_mod.Ancseq(args)
            os.makedirs(runner.out_dir_10)
            os.makedirs(runner.out_dir_20)

            (Path(runner.out_dir_10) / "in.fa.state").write_text(
                "# IQ-TREE state\n"
                "Node\tSite\tState\tp_AAA\tp_ATG\n"
                "Node1\t1\tATG\t-0.00000\t0.99996\n"
                "Node1\t2\t???\t0.00000\t0.00000\n"
                "Node1\t3\t-\t0.10000\t0.90000\n"
            )
            (Path(runner.out_dir_20) / "in.fa.binary.state").write_text(
                "Node\tSite\tState\tp_0\tp_1\n"
                "Node1\t1\t0\t0.99990\t0.00010\n"
                "Node1\t2\t0\t0.50000\t0.50000\n"
                "Node1\t3\t1\t0.49999\t0.50001\n"
            )

            stderr_buf = io.StringIO()
            with contextlib.redirect_stderr(stderr_buf):
                runner.merge_results()

            merged_lines = (
                Path(runner.out_dir_30) / "ancestral_state_result.tsv"
            ).read_text().splitlines()
            self.assertEqual(
                merged_lines[1], "Node1\t1\tATG\t0.00000\t0.99996\t0.00010"
            )
            self.assertEqual(
                merged_lines[2], "Node1\t2\tNNN\t0.00000\t0.00000\t0.50000"
            )
            self.assertEqual(
                merged_lines[3], "Node1\t3\t---\t0.10000\t0.90000\t0.50001"
            )
            fa_with_gap = (
                Path(runner.out_dir_30) / "ancestral_state_result_with_gap.fasta"
            ).read_text()
            self.assertEqual(fa_with_gap, ">Node1\nATGNNN---\n")
            fa_ungapped = (
                Path(runner.out_dir_30) / "ancestral_state_result.fasta"
            ).read_text()
            self.assertEqual(fa_ungapped, ">Node1\nATGNNN\n")
            self.assertIn("no observed characters", stderr_buf.getvalue())

    def test_all_missing_column_consistent_across_all_outputs_even_with_low_min_gap(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nM*\n>b\nM*\n>c\nM*\n")
            # Even with low min_gap_prob (0.05) and GTR2+FO-like gap prob 0.074, pure missing site 2 stays X
            args = _make_args(td, fa, mode="AA", min_gap_prob=0.05)
            runner = ancseq_mod.Ancseq(args)
            os.makedirs(runner.out_dir_10)
            os.makedirs(runner.out_dir_20)

            (Path(runner.out_dir_20) / "in.fa.binary").write_text(
                ">a\n0-\n>b\n0-\n>c\n0-\n"
            )
            (Path(runner.out_dir_10) / "in.fa.state").write_text(
                "Node\tSite\tState\tp_M\tp_L\n"
                "Node1\t1\tM\t0.99000\t0.01000\n"
                "Node1\t2\t-\t0.02000\t0.10110\n"
            )
            (Path(runner.out_dir_20) / "in.fa.binary.state").write_text(
                "Node\tSite\tState\tp_0\tp_1\n"
                "Node1\t1\t0\t1.00000\t0.00000\n"
                "Node1\t2\t0\t0.92600\t0.07400\n"
            )

            with contextlib.redirect_stderr(io.StringIO()):
                runner.merge_results()
            runner.sort_ambiguous_states()

            fa_out = (Path(runner.out_dir_30) / "ancestral_state_result.fasta").read_text()
            sort_lines = (Path(runner.out_dir_30) / "ancestral_state_result.sort.tsv").read_text().splitlines()
            self.assertEqual(fa_out, ">Node1\nMX\n")
            self.assertEqual(sort_lines[1].split("\t")[2], "X")
            self.assertEqual(sort_lines[1].split("\t")[7], "0.00000")

    def test_merge_results_detects_mismatched_line_counts(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nA\n>b\nA\n>c\nA\n")
            args = _make_args(td, fa, mode="AA")
            runner = ancseq_mod.Ancseq(args)
            os.makedirs(runner.out_dir_10)
            os.makedirs(runner.out_dir_20)
            (Path(runner.out_dir_10) / "in.fa.state").write_text(
                "Node\tSite\tState\tp_A\tp_C\nNode1\t1\tA\t1.0\t0.0\nNode1\t2\tC\t0.0\t1.0\n"
            )
            (Path(runner.out_dir_20) / "in.fa.binary.state").write_text(
                "Node\tSite\tState\tp_0\tp_1\nNode1\t1\t0\t1.0\t0.0\n"
            )
            with contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit):
                    runner.merge_results()

    def test_calculate_codon_prob_stop_trailing_gap_mixed_gap_and_nnn_consistency(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nAT-TAANNN---\n>b\nATGTAANNN---\n>c\nATGTAANNN---\n")
            args = _make_args(td, fa, mode="DNA", min_gap_prob=0.5, min_prob=0.05)
            runner = ancseq_mod.Ancseq(args)
            os.makedirs(runner.out_dir_30)

            # Codon 1: mixed gap (A, T, -) -> warns mixed gap
            # Codon 2: terminal stop TAA followed by NNN and --- -> NOT internal stop (no false positive!)
            # Codon 3: N, N, N -> State 'NNN' in codon_prob and 'NNN'/'X' in sort.tsv
            # Codon 4: ---
            (Path(runner.out_dir_30) / "ancestral_state_result.tsv").write_text(
                "Node\tSite\tState\tA\tC\tG\tT\t-\n"
                "Node1\t1\tA\t0.90000\t0.04000\t0.03000\t0.03000\t0.00000\n"
                "Node1\t2\tT\t0.03000\t0.04000\t0.03000\t0.90000\t0.00000\n"
                "Node1\t3\t-\t0.03000\t0.04000\t0.90000\t0.03000\t0.90000\n"
                "Node1\t4\tT\t0.10000\t0.05000\t0.05000\t0.80000\t0.00000\n"
                "Node1\t5\tA\t0.90000\t0.04000\t0.03000\t0.03000\t0.00000\n"
                "Node1\t6\tA\t0.90000\t0.04000\t0.03000\t0.03000\t0.00000\n"
                "Node1\t7\tN\t0.25000\t0.25000\t0.25000\t0.25000\t0.00000\n"
                "Node1\t8\tN\t0.25000\t0.25000\t0.25000\t0.25000\t0.00000\n"
                "Node1\t9\tN\t0.25000\t0.25000\t0.25000\t0.25000\t0.00000\n"
                "Node1\t10\t-\t0.25000\t0.25000\t0.25000\t0.25000\t0.99000\n"
                "Node1\t11\t-\t0.25000\t0.25000\t0.25000\t0.25000\t0.99000\n"
                "Node1\t12\t-\t0.25000\t0.25000\t0.25000\t0.25000\t0.99000\n"
            )
            stderr_buf = io.StringIO()
            with contextlib.redirect_stderr(stderr_buf):
                runner.calculate_codon_prob()
            runner.sort_ambiguous_codon()

            err_txt = stderr_buf.getvalue()
            self.assertIn("mixed gap/non-gap calls", err_txt)
            self.assertNotIn("internal (non-terminal) codon(s)", err_txt)

            codon_lines = (
                Path(runner.out_dir_30) / "ancestral_state_result.codon_prob.tsv"
            ).read_text().splitlines()
            sort_lines = (
                Path(runner.out_dir_30) / "ancestral_state_result.sort.tsv"
            ).read_text().splitlines()
            # Codon 3 is NNN in codon_prob and NNN / X in sort.tsv
            self.assertEqual(codon_lines[3].split("\t")[2], "NNN")
            s3 = sort_lines[2].split("\t")
            self.assertEqual(s3[2], "NNN")
            self.assertEqual(s3[12], "X")

    def test_sort_ambiguous_states_fixed_columns_and_top1_always_present(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "in.fa"
            fa.write_text(">a\nACGT\n>b\nACGT\n>c\nACGT\n")
            for max_rep in (1, 5, 10):
                args = _make_args(
                    td,
                    fa,
                    mode="DNA",
                    stop_codon_prob=True,
                    max_report=max_rep,
                    min_prob=0.5,
                    min_gap_prob=0.5,
                )
                runner = ancseq_mod.Ancseq(args)
                os.makedirs(runner.out_dir_30, exist_ok=True)
                (Path(runner.out_dir_30) / "ancestral_state_result.tsv").write_text(
                    "Node\tSite\tState\tA\tC\tG\tT\t-\n"
                    "Node1\t1\tA\t0.40000\t0.30000\t0.20000\t0.10000\t0.00000\n"
                    "Node1\t2\t-\t0.25000\t0.25000\t0.25000\t0.25000\t0.90000\n"
                )
                runner.sort_ambiguous_states()
                lines = (
                    Path(runner.out_dir_30) / "ancestral_state_result.sort.tsv"
                ).read_text().splitlines()
                expected_cols = 2 + 2 * max_rep
                self.assertEqual(len(lines[0].split("\t")), expected_cols)
                self.assertEqual(len(lines[1].split("\t")), expected_cols)
                self.assertEqual(lines[0].split("\t")[2], "A")
                self.assertEqual(lines[0].split("\t")[2 + max_rep], "0.40000")

    def test_fake_iqtree_end_to_end_asr_only_no_gaps_and_run_info(self):
        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            fa = td_path / "seq.fa"
            fa.write_text(">a\nAA\n>b\nAC\n>c\nAA\n")
            (td_path / "seq.fa.treefile").write_text("(a:0.1,b:0.1,c:0.1)Node1;\n")

            fake_bin = td_path / "iqtree"
            fake_bin.write_text(
                "#!/usr/bin/env python3\n"
                "import sys\n"
                "if '--version' in sys.argv:\n"
                "    print('IQ-TREE version 3.1.4')\n"
                "    sys.exit(0)\n"
                "print('IQ-TREE version 3.1.4')\n"
                "s_idx = sys.argv.index('-s') + 1\n"
                "seq_path = sys.argv[s_idx]\n"
                "with open(seq_path + '.treefile', 'w') as f:\n"
                "    f.write('(a:0.1,b:0.1,c:0.1)Node1;\\n')\n"
                "with open(seq_path + '.log', 'w') as f:\n"
                "    f.write('Best-fit model: JTT+G4 chosen according to BIC\\n')\n"
                "with open(seq_path + '.state', 'w') as f:\n"
                "    f.write('Node\\tSite\\tState\\tp_A\\tp_C\\n')\n"
                "    f.write('Node1\\t1\\tA\\t0.99000\\t0.01000\\n')\n"
                "    f.write('Node1\\t2\\tA\\t0.60000\\t0.40000\\n')\n"
            )
            fake_bin.chmod(0o755)

            out_dir = td_path / "run_out"
            orig_path = os.environ.get("PATH", "")
            try:
                os.environ["PATH"] = f"{td_path}:{orig_path}"
                with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                    ancseq_mod.main(
                        ["-s", str(fa), "-m", "AA", "-o", str(out_dir), "--asr-only"]
                    )
            finally:
                os.environ["PATH"] = orig_path

            run_info = (out_dir / "run_info.txt").read_text()
            self.assertIn("ancseq version 1.5.0", run_info)
            self.assertIn("IQ-TREE version 3.1.4", run_info)
            self.assertIn("Model: JTT+G4", run_info)
            self.assertIn("Indel model: JC2", run_info)
            self.assertTrue((out_dir / "30_result" / "ancestral_state_result.tsv.gz").is_file())
            self.assertEqual(
                (out_dir / "30_result" / "ancestral_state_result.fasta").read_text(),
                ">Node1\nAA\n",
            )

    def test_version_matches(self):
        self.assertEqual(ancseq.__version__, "1.5.0")


if __name__ == "__main__":
    unittest.main()
