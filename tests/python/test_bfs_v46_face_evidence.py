import importlib.util
import sys
import unittest
from pathlib import Path

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "scripts"
    / "analyze_bfs_face_forensics_v46.py"
)
spec = importlib.util.spec_from_file_location("bfs_v46_face", SCRIPT)
mod = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = mod
spec.loader.exec_module(mod)


def sci(value):
    return f"{value:.17e}"


def record(iteration, component, conv=4.0, u=2.0, mass=2.0):
    # Producer-coherent block for selected cell 2: one CELL record followed
    # by its four FACE records, doubles scientific with 17 decimal digits.
    visc, transpose, pressure, body = 1.0, 0.5, 1.0, -0.25
    bounded = -u * mass
    physical = conv + visc + transpose + pressure + body
    face_operator = physical + bounded
    closure_scale = (
        abs(conv)
        + abs(visc)
        + abs(transpose)
        + abs(pressure)
        + abs(body)
        + abs(bounded)
        + 10.0
    )
    lines = [
        (
            "POST_SST_FACE_CELL_V46 "
            f"iteration={iteration} component={component} cell=2 faces=4 "
            f"u={sci(u)} bounded_mode=1 conv={sci(conv)} visc={sci(visc)} "
            f"transpose={sci(transpose)} pressure={sci(pressure)} "
            f"body={sci(body)} mass_div={sci(mass)} bounded={sci(bounded)} "
            f"collocated_delta={sci(2.0)} physical={sci(physical)} "
            f"face_operator={sci(face_operator)} csr={sci(face_operator)} "
            f"closure={sci(0.0)} closure_scale={sci(closure_scale)} "
            "face_ok=1 csr_ok=1 all_csr_ok=1 "
            f"nu_t={sci(0.005)} k={sci(3.0)} omega={sci(500.0)} "
            "committed=0 qualified=0"
        )
    ]
    faces = [
        (20, 2, 102, 1, "internal", mass, conv, visc, transpose, 2.0),
        (21, 2, -1, 1, "wall", 0.0, 0.0, 0.0, 0.0, 0.0),
        (22, 202, 2, -1, "internal", 0.0, 0.0, 0.0, 0.0, 0.0),
        (23, 2, -1, 1, "inlet", 0.0, 0.0, 0.0, 0.0, 0.0),
    ]
    for face, owner, neighbour, sign, patch, m, c, v, t, d in faces:
        lines.append(
            "POST_SST_FACE_V46 "
            f"iteration={iteration} component={component} cell=2 "
            f"face={face} owner={owner} neighbour={neighbour} sign={sign} "
            f"patch={patch} mass={sci(m)} conv={sci(c)} visc={sci(v)} "
            f"transpose={sci(t)} collocated_delta={sci(d)} "
            "committed=0 qualified=0"
        )
    return lines


def log(*iterations, **kwargs):
    lines = []
    for iteration in iterations:
        for component in (0, 1):
            lines += record(iteration, component, **kwargs)
    return "\n".join(lines) + "\n"


LOG = log(59)


class EvidenceTests(unittest.TestCase):
    def test_valid_evidence_only(self):
        d = mod.certify(LOG, (2,))
        self.assertEqual(d["status"], "DIAGNOSTIC_ONLY_UNQUALIFIED")
        self.assertFalse(d["physically_converged"])
        self.assertEqual(d["faces"], 8)
        self.assertEqual(d["iterations"], [59])

    def test_consecutive_phase_decomposition(self):
        lines = []
        for iteration, conv in ((59, 4.0), (60, 5.0)):
            for component in (0, 1):
                lines += record(iteration, component, conv=conv)
        d = mod.certify("\n".join(lines) + "\n", (2,))
        change = d["consecutive_phase_deltas"]
        self.assertEqual(len(change), 2)
        self.assertEqual((change[0]["from"], change[0]["to"]), (59, 60))
        self.assertAlmostEqual(change[0]["delta_csr"], 1.0)
        self.assertAlmostEqual(change[0]["delta_terms"]["conv"], 1.0)
        self.assertEqual(change[0]["dominant_terms"][0], "conv")
        self.assertAlmostEqual(change[0]["most_changed_faces"][0]["delta_fv_face"], 1.0)

    def test_mass_flux_direction_switch(self):
        # Preserve the bounded term and the convective ledger while flipping
        # the signed oriented mass flux (zero velocity coefficient here).
        lines = []
        for iteration, mass in ((59, 2.0), (60, -2.0)):
            for component in (0, 1):
                lines += record(iteration, component, u=0.0, mass=mass)
        result = mod.certify("\n".join(lines) + "\n", (2,))
        self.assertEqual(
            result["consecutive_phase_deltas"][0]["mass_flux_direction_reversals"], 1
        )

    def test_phase_gap_does_not_pretend_continuity(self):
        d = mod.certify(log(59, 61), (2,))
        self.assertFalse(d["consecutive_phase_deltas"])

    def test_changed_face_identity_rejected(self):
        later = log(60).replace("patch=wall", "patch=step_wall", 1)
        with self.assertRaises(ValueError):
            mod.certify(LOG + later, (2,))

    def test_nonfinite(self):
        with self.assertRaises(ValueError):
            mod.certify(LOG.replace(f"nu_t={sci(0.005)}", "nu_t=nan", 1), (2,))

    def test_false_certificate(self):
        with self.assertRaises(ValueError):
            mod.certify(LOG.replace("qualified=0", "qualified=1", 1), (2,))

    def test_missing_face(self):
        with self.assertRaises(ValueError):
            mod.certify("\n".join(LOG.splitlines()[:-1]) + "\n", (2,))

    def test_duplicate_face(self):
        lines = LOG.splitlines()
        lines.insert(2, lines[1])
        with self.assertRaises(ValueError):
            mod.certify("\n".join(lines) + "\n", (2,))

    def test_bad_mass(self):
        with self.assertRaises(ValueError):
            mod.certify(LOG.replace(f"mass={sci(2.0)}", f"mass={sci(3.0)}", 1), (2,))

    def test_bad_pressure(self):
        with self.assertRaises(ValueError):
            mod.certify(
                LOG.replace(f"pressure={sci(1.0)}", f"pressure={sci(2.0)}", 1), (2,)
            )

    def test_bad_orientation(self):
        with self.assertRaises(ValueError):
            mod.certify(LOG.replace("sign=1", "sign=-1", 1), (2,))

    def test_bad_closure(self):
        with self.assertRaises(ValueError):
            mod.certify(LOG.replace(f"csr={sci(2.25)}", f"csr={sci(2.8)}", 1), (2,))

    def test_explicit_diagnostic_error(self):
        with self.assertRaises(ValueError):
            mod.certify(
                LOG + "POST_SST_FACE_ERROR_V46 iteration=59 reason=bad qualified=0\n",
                (2,),
            )


if __name__ == "__main__":
    unittest.main()
