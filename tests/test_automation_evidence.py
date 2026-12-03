from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from src.metauq_assembly_evidence import audit_assemblies
from src.metauq_recovery import inspect_recovery


class TestAutomationEvidence(unittest.TestCase):
    def test_native_membership_requires_matching_assembly_and_binner(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "contigs.fa").write_text(">a\nAAA\n>b\nCCCCC\n")
            memberships = root / "mappings.tsv"
            memberships.write_text(
                "assembly_id\tcontig_id\tbinner\tbin_id\n"
                "MEGAHIT-S10\ta\tSemiBin2\tother-bin\n"
                "MEGAHIT-S1\ta\tMetaBAT2\tother-binner\n"
                "MEGAHIT-S1\tb\tSemiBin2\tbin.1.fa\n"
            )
            manifest = root / "manifest.tsv"
            manifest.write_text(
                "run_id\tworkflow\tassembly_id\tsamples\tassembler\tbinner\tcontigs\tbin_evidence\tbin_source\n"
                "run1\tnf-core/mag\tMEGAHIT-S1\tS1\tMEGAHIT\tSemiBin2\tcontigs.fa\tnfcore_map\tmappings.tsv\n"
                "run2\tnf-core/mag\tMEGAHIT-S9\tS9\tMEGAHIT\tSemiBin2\tcontigs.fa\tnfcore_map\tmappings.tsv\n"
            )
            measured, unknown = audit_assemblies(manifest)
            self.assertEqual(measured["binned_bp_fraction"], 5 / 8)
            self.assertEqual(unknown["bin_evidence_state"], "UNAVAILABLE")
            self.assertIsNone(unknown["binned_bp"])
            with memberships.open("a") as out:
                out.write("MEGAHIT-S1\tbad-id\tSemiBin2\tbin.1.fa\n")
            with self.assertRaisesRegex(ValueError, "bin members absent"):
                audit_assemblies(manifest)

    def test_failure_classification_prefers_slurm_over_exit_code(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            trace = root / "trace.tsv"
            trace.write_text(
                "name\tstatus\texit\tnative_id\tattempt\n"
                "ASSEMBLE (s)\tCACHED\t0\t99\t1\n"
                "BIN (s)\tFAILED\t137\t100\t1\n"
                "BIN (s)\tCOMPLETED\t0\t101\t2\n"
                "AUDIT (s)\tFAILED\t137\t102\t1\n"
                "PROFILE (s)\tFAILED\t143\t103\t1\n"
            )
            accounting = root / "accounting.psv"
            accounting.write_text(
                "JobIDRaw|State|ReqMem\n"
                "100|OUT_OF_MEMORY|16G\n"
                "103|TIMEOUT|4G\n"
                "103.batch|CANCELLED|\n"
            )
            result = inspect_recovery(trace, accounting)
            incidents = {row["task"]: row for row in result["incidents"]}
            self.assertEqual(result["task_counts"]["cached"], 1)
            self.assertEqual(incidents["BIN (s)"]["observed_cause"], "memory_limit")
            self.assertEqual(incidents["BIN (s)"]["action"], "none_completed_in_trace")
            self.assertEqual(incidents["PROFILE (s)"]["action"], "retry_with_more_time")
            self.assertEqual(incidents["AUDIT (s)"]["observed_cause"], "signal_137_unresolved")
