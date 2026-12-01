"""Discovery and live execution of local CPU tests. No network service."""
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import threading
import time
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[2]
DEFAULT_BUILD = ROOT / "build" / "mhd-cpu"
HIDDEN = getattr(subprocess, "CREATE_NO_WINDOW", 0)
EXTRA = {
    "torus_floor_96": ("96", "0.125", "--compare"),
    "torus_heat_96": ("96", "0.125", "--repair-control"),
    "torus_half_96": ("96", "0.5", "--repair-control"),
    "torus_192": ("192", "0.125"),
}
NAMES = {
    "grmhd_s1": "Kerr grid and geometry", "grmhd_s1_consolidation": "Geometry oracles",
    "grmhd_s2": "Fluid recovery", "grmhd_s3": "Hydrodynamic shocks and HDF5",
    "grmhd_s4_bondi": "Bondi–Michel accretion", "grmhd_s4_bondi_counter_control": "Bondi · source removed",
    "grmhd_s4_torus": "Hydrodynamic torus equilibrium", "grmhd_s4_torus_counter_control": "Torus · source reduced",
    "grmhd_s5_magnetic": "Magnetic conversions", "grmhd_s5_ct": "Constrained transport",
    "grmhd_s5_shocks": "Magnetised shocks", "grmhd_s5_fans": "Alfvén and rarefactions",
    "grmhd_s5_kerr": "Magnetism in Kerr", "grmhd_s6_limits": "Floors and boundaries",
    "grmhd_s6_ring": "Periodic ring", "grmhd_s7_loop_smoke": "Torus · floor sensitivity",
    "grmhd_s7_repair_control": "Torus · repair doubled", "grmhd_s7_mri_column": "Local MRI growth",
    "torus_floor_96": "Torus 96×64 · floor · T/8", "torus_heat_96": "Torus 96×64 · repair · T/8",
    "torus_half_96": "Torus 96×64 · repair · T/2", "torus_192": "Torus 192×128 · nominal · T/8",
}


def shown(path):
    """Render a path for display, relative to the repository root.

    The footer label, the exported log and the command echo are all read by
    someone other than the person who ran the tests: the log gets attached to a
    report and the window gets captured for the documentation. An absolute path
    would publish the directory layout of the machine, so nothing here ever
    displays one. A path inside the repository is shown from the root down, as
    in build/mhd-cpu, and a path outside it is reduced to its own last
    component. Only the displayed text changes; every path actually handed to a
    subprocess stays absolute.
    """
    resolved = Path(path).resolve()
    try:
        return resolved.relative_to(ROOT).as_posix()
    except ValueError:
        return resolved.name


def discover(build):
    cache = (build / "CMakeCache.txt").read_text(encoding="utf-8", errors="replace")
    if not re.search(r"^BHSIM_CUDA:BOOL=(OFF|FALSE|0|NO)$", cache, re.M | re.I):
        raise ValueError("This build must be configured with -DBHSIM_CUDA=OFF.")
    env = dict(os.environ, BHSIM_LIVE="1")
    hdf = re.search(r"^HDF5_ROOT:[^=]+=(.+)$", cache, re.M)
    if hdf and os.name == "nt":
        env["PATH"] = str(Path(hdf[1]) / "bin") + os.pathsep + env.get("PATH", "")
    # Even a listing can replace Testing/Temporary/LastTest.log. Use a separate
    # CTest root for discovery, keeping the real test working directories.
    with TemporaryDirectory(prefix="bhsim-ctest-") as temp:
        (Path(temp)/"CTestTestfile.cmake").write_text(f"subdirs([==[{build.resolve().as_posix()}]==])\n",
                                                      encoding="utf-8")
        cmd = ["ctest", "--test-dir", temp, "--show-only=json-v1"]
        data = subprocess.check_output(cmd, env=env, creationflags=HIDDEN, stderr=subprocess.STDOUT)
    tests = {t["name"]: t.get("command", []) for t in json.loads(data)["tests"] if t["name"].startswith("grmhd_")}
    if not tests:
        raise ValueError("No GRMHD test registered in this build.")
    return tests, env


class Worker:
    """One campaign. Queue messages are consumed only by the Tk thread."""
    def __init__(self, build, tests, env, keys, events):
        self.build, self.tests, self.env = build, tests, env
        self.keys, self.events = keys, events
        self.cancel = threading.Event()
        self.lock = threading.Lock()
        self.process = None
        self.job = None
        self.log = None
        self.log_path = None
        self.started=time.monotonic()

    def send(self, kind, key="", value=""):
        now=time.monotonic()
        if self.log:
            try:
                self.log.write(f"{now-self.started:10.3f}  {key or 'campaign'}  {kind}  {value}\n")
            except OSError as exc:
                self.events.put(("notice","","Log on disk: "+str(exc),now))
                self.log.close()
                self.log=None
        self.events.put((kind, key, value, now))

    def stop(self):
        self.cancel.set()
        with self.lock:
            p = self.process
            if p is None or p.poll() is not None:
                return
            if len(self.keys)==1 and self.keys[0] in EXTRA:
                p.terminate()
                return
            if self.job:
                self.job.stop()
            else:
                try:
                    os.killpg(p.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass

    def run(self):
        direct = len(self.keys) == 1 and self.keys[0] in EXTRA
        key = self.keys[0] if direct else ""
        try:
            try:
                folder=self.build/"observatory"
                folder.mkdir(exist_ok=True)
                self.log_path=folder/f"{time.strftime('%Y%m%d-%H%M%S')}-{time.time_ns()}.log"
                self.log=self.log_path.open("x",encoding="utf-8",buffering=1)
                self.send("notice",value="Local log: "+shown(self.log_path))
            except OSError as exc:
                self.send("notice",value="Log on disk unavailable: "+str(exc))
            if direct:
                command = self.tests["grmhd_s7_loop_smoke"]
                if not command:
                    raise FileNotFoundError("Build the grmhd_s7_loop target.")
                cmd = [command[0], *EXTRA[key]]
            else:
                selection = "|".join(re.escape(k) for k in self.keys)
                cmd = ["ctest", "--test-dir", str(self.build), "-j", "1", "-V", "-R", f"^({selection})$"]
            # Echoed for the record, so the absolute arguments are displayed
            # from the repository root down; cmd itself is left untouched.
            self.send("command", value=subprocess.list2cmdline(
                [shown(c) if os.path.isabs(c) else c for c in cmd]))
            with self.lock:
                if self.cancel.is_set():
                    return
                gated=os.name=="nt" and not direct
                if gated:
                    from windows_job import Job
                    self.job=Job()
                    # Keep CTest behind a one-byte gate until our process tree is
                    # assigned. This prevents an early child escaping cancellation.
                    gate=("import subprocess,sys; "
                          "sys.exit(subprocess.call(sys.argv[1:],stdin=subprocess.DEVNULL,stdout=sys.stdout.buffer,"
                          "stderr=sys.stderr.buffer,creationflags=subprocess.CREATE_NO_WINDOW) "
                          "if sys.stdin.buffer.read(1)==b'1' else 1)")
                    interpreter=Path(sys.executable)
                    if interpreter.name.lower()=="pythonw.exe":
                        interpreter=interpreter.with_name("python.exe")
                    cmd=[str(interpreter),"-c",gate,*cmd]
                p = subprocess.Popen(cmd, cwd=self.build, env=self.env, stdout=subprocess.PIPE,
                                     stdin=subprocess.PIPE if gated else subprocess.DEVNULL,
                                     stderr=subprocess.STDOUT, creationflags=HIDDEN,
                                     start_new_session=os.name != "nt")
                if gated:
                    try:
                        self.job.attach(p.pid)
                        p.stdin.write(b"1")
                        p.stdin.close()
                    except OSError:
                        p.terminate()
                        p.wait()
                        raise
                self.process = p
            if direct:
                self.send("begin", key)
            finished=set()
            with p.stdout:
                for raw in p.stdout:
                    try:
                        line = raw.decode("utf-8").rstrip("\r\n")
                    except UnicodeDecodeError:
                        line = raw.decode("cp1252", errors="replace").rstrip("\r\n")
                    if not direct:
                        begin = re.match(r"\s*Start\s+\d+:\s+(\S+)", line)
                        result = re.match(r"\s*\d+/\d+ Test\s+#\d+:\s+(\S+)\s+\.+\s+(.*)", line)
                        if begin:
                            key = begin[1]
                            self.send("begin", key)
                        if result:
                            finished.add(result[1])
                            self.send("line", result[1], line)
                            verdict="Passed" if result[2].startswith("Passed") else "Failed"
                            self.send("end", result[1], "Interrupted" if self.cancel.is_set() else verdict)
                            key = ""
                            continue
                        line = re.sub(r"^\d+: ?", "", line)
                    self.send("line", key, line)
            code = p.wait()
            if not direct and not code and not self.cancel.is_set() and finished!=set(self.keys):
                self.send("error",key,"CTest finished without giving the verdict of every requested test.")
                code=1
            if direct and not self.cancel.is_set():
                self.send("end", key, "Passed" if code == 0 else "Failed")
            self.send("exit", value=code)
        except (OSError, ValueError, KeyError) as exc:
            self.send("error", key, str(exc))
        finally:
            with self.lock:
                if self.job: self.job.close()
                self.job=None
            self.send("done", value=self.cancel.is_set())
            if self.log: self.log.close()
