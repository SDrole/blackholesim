"""Integration checks against the compiled CPU build. Run from the repository root."""
import subprocess
import time
import tkinter as tk
import unittest

from app import Observatory
from runner import DEFAULT_BUILD, HIDDEN, discover


class LiveTests(unittest.TestCase):
    def test_observing_preserves_pilot_results(self):
        tests, live = discover(DEFAULT_BUILD)
        quiet = live.copy()
        quiet.pop("BHSIM_LIVE")
        command = tests["grmhd_s7_loop_smoke"]

        def output(env):
            result = subprocess.check_output(command, cwd=DEFAULT_BUILD, env=env, creationflags=HIDDEN)
            return [line for line in result.splitlines() if not line.startswith((b"@", b"seconds="))]

        self.assertEqual(output(quiet), output(live))

    def test_live_window_stop_and_restart(self):
        root = tk.Tk()
        root.withdraw()
        window = Observatory(root, DEFAULT_BUILD)
        self.addCleanup(root.destroy)
        # A long direct run gives the reader time to receive multiple snapshots.
        choice = next(k for k,v in window.programs.items() if v == ["torus_half_96"])
        window.preset.set(choice)
        window.launch()

        def wait_until(pred, timeout=30):
            end = time.monotonic() + timeout
            while time.monotonic() < end:
                root.update()
                if pred():
                    return
                time.sleep(.025)
            window.stop()
            self.fail("Timed out waiting for live state")

        record = window.records["torus_half_96"]
        curve = ("96x64", "T", "poloidal", "Global")
        wait_until(lambda: len(record.series.get(curve, ())) >= 3 and record.map is not None)
        self.assertEqual(record.status, "Running")
        self.assertTrue(0 < record.x < .5)
        self.assertIn(("96x64", "T", "rho_mean", "Atmosphere"), record.values)
        self.assertEqual(len(record.map[2]), record.map[0]*record.map[1])
        window.stop()
        wait_until(lambda: window.worker is None)
        self.assertEqual(record.status, "Interrupted")
        choice = next(k for k,v in window.programs.items() if v == ["grmhd_s1"])
        window.preset.set(choice)
        window.launch()
        wait_until(lambda: window.worker is None)
        self.assertEqual(window.records["grmhd_s1"].status, "Passed")


if __name__=="__main__":
    unittest.main()
