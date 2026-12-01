import copy
import tempfile
from pathlib import Path
import unittest
from threading import Lock
from unittest.mock import patch
import time
import contextlib
import io

import numpy as np

from workflow import HERE, accepted_config_hashes, closest_image, foldx_energy, four_state_contrast, kabsch, read_fasta, read_json, sampling_only_change, sha, validate_sequences, variants, write_json


class SamplingBudgetTests(unittest.TestCase):
    def test_shorter_sampling_reuses_physical_inputs_but_changed_water_does_not(self):
        current = read_json(HERE / "config.json")
        previous = copy.deepcopy(current)
        previous["md"].update(production_ns=10, velocity_seeds=[1101, 2202, 3303])
        previous["md"].pop("queue_wall_hours")
        self.assertTrue(sampling_only_change(previous, current))
        bad = copy.deepcopy(current)
        bad["md"]["padding_nm"] = 0.5
        self.assertFalse(sampling_only_change(previous, bad))

    def test_config_compatibility_requires_exact_verified_transition(self):
        with tempfile.TemporaryDirectory() as td:
            work = Path(td)
            current = read_json(HERE / "config.json")
            previous = copy.deepcopy(current)
            previous["md"]["production_ns"] = 10
            write_json(work / "previous.json", previous)
            write_json(work / "config.json", current)
            transition = {"previous_config_relative": "previous.json", "previous_config_sha256": sha(work / "previous.json"), "new_config_sha256": sha(work / "config.json")}
            write_json(work / "sampling_transition.json", transition)
            self.assertEqual(len(accepted_config_hashes(work)), 2)
            current["md"]["forcefields"] = ["unvalidated.xml"]
            write_json(work / "config.json", current)
            transition["new_config_sha256"] = sha(work / "config.json")
            write_json(work / "sampling_transition.json", transition)
            with self.assertRaisesRegex(ValueError, "Physical settings"):
                accepted_config_hashes(work)

    def test_budget_expiry_is_explicit(self):
        from md_gpu import BudgetExpired, check_budget
        with patch.dict("os.environ", {"APC_DEADLINE_UNIX": "1"}):
            with self.assertRaises(BudgetExpired):
                check_budget()


class SequenceTests(unittest.TestCase):
    def setUp(self):
        self.config = read_json(HERE / "config.json")

    def test_natural_full_states_include_all_three_differences(self):
        self.assertEqual(variants(self.config, "NN"), {("A", 549): "I", ("A", 590): "M", ("B", 291): "I"})
        self.assertEqual(variants(self.config, "VN")[("A", 590)], "V")

    def test_local_profile_does_not_silently_test_v590(self):
        v = variants(self.config, "NN", [535, 560])
        self.assertNotIn(("A", 590), v)
        self.assertEqual(v[("A", 549)], "I")

    def test_original_inputs_and_sequence_checksums(self):
        repo = HERE.parent
        if not (repo / self.config["fasta"]["V"]).exists():
            self.skipTest("Original repository not mounted; use audited work/manifest on server")
        sequences = {a: read_fasta(repo / p) for a, p in self.config["fasta"].items()}
        validate_sequences(self.config, sequences)
        bad = copy.deepcopy(sequences)
        bad["N"]["B"] = "A" + bad["N"]["B"][1:]
        with self.assertRaisesRegex(ValueError, "checksum"):
            validate_sequences(self.config, bad)


class EnergyTests(unittest.TestCase):
    def test_interaction_energy_is_not_total_folding_energy(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "energy.fxout"
            p.write_text("FoldX header\nPdb\tGroup1\tGroup2\tTotal Energy\tInteraction Energy\nmut.pdb\tA\tB\t999\t-12.5\n")
            self.assertEqual(foldx_energy(p), -12.5)

    def test_ambiguous_multiple_interfaces_are_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "energy.fxout"
            p.write_text("Pdb\tInteraction Energy\na\t-2\nb\t-4\n")
            with self.assertRaisesRegex(ValueError, "one A-B"):
                foldx_energy(p)

    def test_additive_effects_cancel_in_interaction_contrast(self):
        # A variant has effect +3 and B variant effect +2, no coupling.
        self.assertEqual(four_state_contrast({"VV": 0, "VN": 2, "NV": 3, "NN": 5})["mixed_minus_parental_sum_kcal_mol"], 0)

    def test_mixed_penalty_and_directions_are_retained(self):
        r = four_state_contrast({"VV": 0, "VN": 2, "NV": 1, "NN": 0})
        self.assertEqual(r["mixed_minus_parental_sum_kcal_mol"], 3)
        self.assertEqual(r["V_emi2_partner_swap_kcal_mol"], 2)
        self.assertEqual(r["N_emi2_partner_swap_kcal_mol"], 1)

    def test_missing_state_cannot_be_called_no_effect(self):
        with self.assertRaises(ValueError):
            four_state_contrast({"VV": 0, "NN": 0})


class QueueTests(unittest.TestCase):
    def test_expired_queue_never_starts_a_task(self):
        from batch_md import dispatch
        called = []
        with self.assertRaises(TimeoutError):
            dispatch([["never"]], ["0", "1"], runner=lambda *a, **k: called.append(a), deadline=time.time()-1)
        self.assertFalse(called)

    def test_two_devices_dispatch_each_task_once_without_sharing_device(self):
        from batch_md import dispatch
        guard, active, seen = Lock(), set(), []
        def fake_runner(command, *, check, env):
            gpu = env["APC_GPU"]
            with guard:
                self.assertNotIn(gpu, active)
                active.add(gpu)
                seen.append(command[0])
            time.sleep(.002)
            with guard:
                active.remove(gpu)
        commands = [[str(n)] for n in range(24)]
        with contextlib.redirect_stdout(io.StringIO()):
            dispatch(commands, ["0", "1"], runner=fake_runner)
        self.assertEqual(sorted(seen, key=int), [str(n) for n in range(24)])
        self.assertFalse(active)


class GeometryTests(unittest.TestCase):
    def test_equilibration_restraint_is_invariant_to_periodic_image(self):
        try:
            import openmm as mm
            from openmm import unit
        except ImportError:
            self.skipTest("OpenMM test executes in server environment")
        system = mm.System()
        system.addParticle(12)
        system.setDefaultPeriodicBoxVectors(mm.Vec3(10, 0, 0), mm.Vec3(0, 10, 0), mm.Vec3(0, 0, 10))
        config = read_json(HERE / "config.json")
        force = mm.CustomExternalForce(config["md"]["equilibration_restraint_expression"])
        force.addGlobalParameter("equil_k", 250)
        for name in ("x0", "y0", "z0"):
            force.addPerParticleParameter(name)
        force.addParticle(0, [1, 2, 3])
        system.addForce(force)
        integrator = mm.VerletIntegrator(.001)
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName("Reference"))
        energies = []
        for x in (1.5, 11.5, -8.5):
            context.setPositions([[x, 2, 3]])
            energies.append(context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole))
        np.testing.assert_allclose(energies, [31.25]*3, atol=1e-9)

    def test_interface_metric_detects_displacement_without_refitting_peptide(self):
        from Bio.PDB import PDBParser
        from md_gpu import Geometry
        source = HERE / "work/inputs/dbox/V_seed1/source.pdb"
        if not source.exists():
            self.skipTest("Audited compact inputs not prepared")
        atoms = list(PDBParser(QUIET=True).get_structure("source", source).get_atoms())
        keys = [{"chain": a.parent.parent.id, "residue": a.parent.id[1], "resname": a.parent.resname, "atom": a.name, "element": a.element} for a in atoms]
        xyz = np.array([a.coord for a in atoms], dtype=float) / 10
        geometry = Geometry(keys, xyz, read_json(HERE / "config.json"))
        box = np.eye(3) * 20
        initial = geometry.measure(xyz, box)
        self.assertAlmostEqual(initial["dbox_pose_rmsd_A"], 0, places=8)
        self.assertEqual(initial["native_atom_contact_fraction"], 1)
        displaced = xyz.copy()
        displaced[geometry.peptide] += [0.8, 0, 0]
        moved = geometry.measure(displaced, box)
        self.assertAlmostEqual(moved["dbox_pose_rmsd_A"], 8, places=5)
        self.assertAlmostEqual(moved["cdc20_core_rmsd_A"], 0, places=8)
        self.assertLess(moved["native_atom_contact_fraction"], 1)
        image = xyz.copy()
        image[geometry.peptide] += box[0]
        periodic = geometry.measure(image, box)
        self.assertAlmostEqual(periodic["dbox_pose_rmsd_A"], 0, places=8)

    def test_alignment_removes_only_rigid_body_motion(self):
        reference = np.random.default_rng(3).normal(size=(30, 3))
        rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        moving = reference @ rotation + np.array([12, -2, 8])
        fit, mc, rc = kabsch(moving, reference)
        np.testing.assert_allclose((moving - mc) @ fit + rc, reference, atol=1e-12)

    def test_periodic_translation_preserves_internal_shape(self):
        points = np.array([[9.8, 1, 2], [10.0, 1, 2]])
        moved = closest_image(points, np.array([0, 1, 2]), np.eye(3) * 10)
        np.testing.assert_allclose(moved[1] - moved[0], points[1] - points[0])
        self.assertLess(np.linalg.norm(moved.mean(0) - np.array([0, 1, 2])), 0.2)

    def test_metal_gate_rejects_short_coordination(self):
        from Bio.PDB import Atom, Chain, Model, Residue
        from workflow import zinc_audit
        model = Model.Model(0)
        chain = Chain.Chain("A")
        model.add(chain)
        coords = [(1.57, 0, 0), (-2.2, 0, 0), (0, 2.2, 0), (0, 0, 2.2)]
        for i, xyz in enumerate(coords):
            residue = Residue.Residue((" ", i + 1, " "), "CYS", "")
            residue.add(Atom.Atom("SG", np.array(xyz), 1, 1, " ", " SG ", i + 1, element="S"))
            chain.add(residue)
        zchain = Chain.Chain("D")
        model.add(zchain)
        zr = Residue.Residue(("H_ZN", 1, " "), "ZN", "")
        zr.add(Atom.Atom("ZN", np.zeros(3), 1, 1, " ", " ZN ", 10, element="ZN"))
        zchain.add(zr)
        cfg = read_json(HERE / "config.json")
        cfg["foldx"]["expected_zinc_count"] = 1
        self.assertFalse(zinc_audit(model, cfg)["geometry_gate_passed"])


if __name__ == "__main__":
    unittest.main()
