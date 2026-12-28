"""A mock HPC login node for tests: a real asyncssh server with keyboard-interactive "Duo" MFA,
public-key auth from the fake home's authorized_keys, an SFTP chroot, and a fake SLURM or PBS whose
jobs move PENDING → RUNNING → COMPLETED as they are polled, writing a real LAMMPS log as they go.

The command outputs are synthetic but follow the documented formats of SLURM 23.x / PBS Pro 2022
and Lmod. They are NOT recordings of a real cluster: the remote path is mock-verified only until
``molforge cluster record`` captures the first real probes.
"""
from __future__ import annotations

import functools
import shlex
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath

import asyncssh

FIXTURES = Path(__file__).parent / "fixtures" / "remote"

SINFO_PARTS = ("cpu*|2-00:00:00|120|128|256000|(null)\n"
               "gpu|1-00:00:00|16|64|512000|gpu:a100:4(S:0-1)\n"
               "debug|30:00|4|128|256000|(null)\n")
SINFO_NODES = ("c001|(null)|cpu*\nc002|(null)|cpu*\ng001|gpu:a100:4(S:0-1)|gpu\ng002|gpu:a100:4(S:0-1)|gpu\n")
LMOD_AVAIL = ("/opt/apps/modulefiles/Core:\ncuda/11.8\ncuda/12.2(default)\nopenmpi/4.1.5\npython/3.11\n"
              "/opt/apps/modulefiles/Apps:\nlammps/2Aug2023-gpu\nlammps/29Aug2024-kokkos-cuda\nambertools/23\ngromacs/2023\n")


@dataclass
class FakeJob:
    id: str
    dir: Path
    state: str = "PENDING"
    polls: int = 0
    exit_code: int = 0


@dataclass
class MockCluster:
    root: Path
    scheduler: str = "slurm"
    user: str = "alice"
    password: str = "secret"
    passcode: str = "123456"
    sacct_enabled: bool = True
    # behave like an Intel MPI build whose module sets I_MPI_PMI_LIBRARY to the scheduler's PMI2:
    # a bare `lmp_mpi -h` on the login node aborts in MPI_Init (seen on a real cluster, 2026-11-16)
    intel_mpi_login_abort: bool = False
    lmp_exes: tuple = ("lmp",)
    workdirs: tuple = ("/scratch/{user}",)       # writable job-folder candidates, in probe order
    # GPU builds (module name contains one of these) cannot load on the login node: no libcuda there
    gpu_module_markers: tuple = ()
    _loaded: list = field(default_factory=list)
    # replay of recorded probe outputs (molforge cluster record): command -> (stdout, stderr, exit)
    recorded: dict = field(default_factory=dict)
    lmp_help: str = field(default_factory=lambda: (FIXTURES / "lmp_h_29Aug2024_windows.txt").read_text())
    log_text: str = field(default_factory=lambda: (FIXTURES / "log_ethanol_npt_trimmed.lammps").read_text())
    jobs: dict = field(default_factory=dict)
    next_id: int = 1001
    kbdint_logins: int = 0
    shells: int = 0
    pty: tuple | None = None
    resizes: list = field(default_factory=list)
    commands: list = field(default_factory=list)
    port: int = 0
    server: object = None
    host_key: object = None

    @property
    def home(self) -> str:
        return f"/home/{self.user}"

    def local(self, posix: str) -> Path:
        p = PurePosixPath(posix)
        return self.root.joinpath(*p.parts[1:]) if p.is_absolute() else self.root / p

    # ---- lifecycle (runs on MolForge's SSH loop thread)
    async def start(self):
        self.local(self.home).mkdir(parents=True, exist_ok=True)
        self.host_key = asyncssh.generate_private_key("ssh-ed25519")
        self.server = await asyncssh.listen(
            "127.0.0.1", 0, server_host_keys=[self.host_key], server_factory=lambda: _Server(self),
            process_factory=self._process, sftp_factory=functools.partial(asyncssh.SFTPServer, chroot=str(self.root)),
            allow_scp=False)
        self.port = self.server.sockets[0].getsockname()[1]
        return self

    async def stop(self):
        import asyncio
        self.server.close()
        try:   # a failed test may leave its client connected; never hang the teardown on it
            await asyncio.wait_for(self.server.wait_closed(), 2.0)
        except TimeoutError:
            pass

    # ---- commands
    async def _process(self, process: asyncssh.SSHServerProcess):
        if process.command is None:          # interactive shell (embedded terminal)
            await self._shell(process)
            return
        cmd = process.command or ""
        self.commands.append(cmd)
        out, err, code = self.execute(cmd)
        process.stdout.write(out)
        process.stderr.write(err)
        process.exit(code)

    async def _shell(self, process: asyncssh.SSHServerProcess):
        """A tiny login shell: echo, pwd, cd, exit, plus every command ``execute`` knows."""
        self.shells += 1
        self.pty = (process.get_terminal_type(), process.get_terminal_size()[:2])
        cwd = self.home
        prompt = lambda: f"{self.user}@mock:{cwd.replace(self.home, '~', 1)}$ "
        process.stdout.write(prompt())
        while True:
            try:
                line = await process.stdin.readline()
            except asyncssh.TerminalSizeChanged as e:
                self.resizes.append((e.width, e.height))
                continue
            except (asyncssh.BreakReceived, asyncssh.SignalReceived):
                continue
            if not line:
                break
            cmd = line.strip()
            self.commands.append("[shell] " + cmd)
            if cmd in ("exit", "logout"):
                break
            toks = shlex.split(cmd) if cmd else []
            if not toks:
                out = ""
            elif toks[0] == "cd":
                dest = toks[1] if len(toks) > 1 else self.home
                if self.local(dest).is_dir():
                    cwd, out = dest, ""
                else:
                    out = f"bash: cd: {dest}: No such file or directory\n"
            elif toks[0] == "pwd":
                out = cwd + "\n"
            elif toks[0] == "echo":
                out = " ".join(toks[1:]) + "\n"
            else:
                try:
                    o, e, _code = self.execute(cmd)
                    out = o + e
                except Exception as exc:          # the mock knows few commands; never kill the shell
                    out = f"mock: {toks[0]}: {type(exc).__name__}" + chr(10)
            process.stdout.write(out + prompt())        # asyncssh's PTY line editor turns \n into \r\n
        process.exit(0)

    def execute(self, cmd: str) -> tuple[str, str, int]:
        toks = shlex.split(cmd, posix=True)
        if toks[:2] == ["bash", "-lc"] and toks[2] in self.recorded:
            return self.recorded[toks[2]]
        if toks[:2] == ["bash", "-lc"]:
            if toks[2].startswith("for d in "):          # detect.WORKDIRS: existing, writable work folders
                return "".join(d.format(user=self.user) + "\n" for d in self.workdirs), "", 0
            toks = shlex.split(toks[2], posix=True)
        segs, cur = [], []
        for t in toks:
            if t == "&&":
                segs.append(cur)
                cur = []
            else:
                cur.append(t)
        segs.append(cur)
        cwd, out_all = self.home, ""
        self._loaded = []
        for seg in segs:
            if not seg:
                continue
            if seg[:2] == ["module", "load"]:
                self._loaded += seg[2:]
            if seg[0] == "cd":
                cwd = seg[1]
                if not self.local(cwd).is_dir():
                    return out_all, f"bash: cd: {cwd}: No such file or directory\n", 1
                continue
            out, err, code = self._one(seg, cwd)
            out_all += out
            if code != 0:
                return out_all, err, code
        return out_all, "", 0

    def _one(self, a: list[str], cwd: str, pmi_unset: bool = False) -> tuple[str, str, int]:
        c = a[0]
        if c == "true":
            return "", "", 0
        if c == "printf":
            fmt = a[1]
            if "HOME=%s" in fmt:
                return f"HOME={self.home}|SCRATCH=/scratch/{self.user}|WORK=\n", "", 0
            if fmt == "%s":
                return self.home, "", 0
        if c == "module":
            if a[1:3] == ["-t", "avail"]:
                return LMOD_AVAIL, "", 0
            if a[1] == "load":
                return "", "", 0
        if c == "compgen":
            return "\n".join(self.lmp_exes) + "\n", "", 0
        if c == "env":                                   # env -u VAR ... cmd: run cmd without those variables
            i = 1
            while i < len(a) and a[i] == "-u":
                i += 2
            return self._one(a[i:], cwd, pmi_unset=True)
        if c == "mpirun":
            return self._one(a[3:], cwd, pmi_unset=True)
        if c.startswith("lmp") and "-h" in a:
            if c not in self.lmp_exes:
                return "", f"bash: {c}: command not found\n", 127
            if any(mk in m for m in self._loaded for mk in self.gpu_module_markers):
                return "", (f"{c}: error while loading shared libraries: libcuda.so.1: cannot open shared object "
                            "file: No such file or directory\n"), 127
            if self.intel_mpi_login_abort and not pmi_unset:
                return "", ("Abort(1090575) on node 0 (rank 0 in comm 0): Fatal error in PMPI_Init: Other MPI error\n"
                            "MPIR_pmi_init(168)...: PMI2_Job_GetId returned 14\n"), 1
            return self.lmp_help, "", 0
        if (c == "bash" and a[-1] == "submit.sh" and self.scheduler == "slurm"
                and not (self.local(cwd) / "job.slurm").exists()):            # a multi-job bundle's submit.sh
            jf = self.local(cwd) / ".molforge_jobids"
            listed = {ln.split()[0] for ln in jf.read_text().splitlines() if ln.split()} if jf.exists() else set()
            out_all = ""
            for js in sorted(self.local(cwd).glob("job_*.slurm")):
                if js.name in listed:                                       # the current script skips these
                    out_all += f"{js.name}: already submitted; skipped\n"
                    continue
                out, err, code = self._slurm(["sbatch", "--parsable", js.name], cwd)
                if code:
                    return out_all, err, code
                jid = out.split()[-1]
                with jf.open("a") as f:
                    f.write(f"{js.name} {jid}\n")
                out_all += f"{js.name}: {jid}\n"
            return out_all, "", 0
        if c == "bash" and a[-1] == "submit.sh" and self.scheduler == "slurm":   # a bundle's submit.sh, acted out
            jf = self.local(cwd) / ".molforge_jobid"
            if jf.exists() and jf.read_text().strip():
                return f"Already submitted as job {jf.read_text().strip()}. Delete .molforge_jobid to submit again.\n", "", 1
            out, err, code = self._slurm(["sbatch", "job.slurm"], cwd)
            if code:
                return out, err, code
            jid = out.split()[-1]
            jf.write_text(jid + "\n")
            return f"Submitted job {jid}\n", "", 0
        if self.scheduler == "slurm":
            return self._slurm(a, cwd)
        return self._pbs(a, cwd)

    # ---- SLURM
    def _slurm(self, a, cwd):
        c = a[0]
        if c == "sinfo":
            if a[1:] == ["--version"]:
                return "slurm 23.11.4\n", "", 0
            fmt = a[a.index("-o") + 1] if "-o" in a else ""
            return (SINFO_NODES if "-N" in a else SINFO_PARTS) if fmt else "", "", 0
        if c == "sbatch":
            script = self.local(cwd) / a[-1]
            if not script.exists():
                return "", f"sbatch: error: Unable to open file {a[-1]}\n", 1
            if b"\r\n" in script.read_bytes():
                return "", "sbatch: error: Batch script contains DOS line breaks (\\r\\n)\n", 1
            jid = str(self.next_id)
            self.next_id += 1
            self.jobs[jid] = FakeJob(jid, self.local(cwd))
            return f"Submitted batch job {jid}\n", "", 0
        if c == "squeue":
            jid = a[a.index("-j") + 1]
            j = self.jobs.get(jid)
            if j is None:
                return "", "slurm_load_jobs error: Invalid job id specified\n", 1
            self._advance(j)
            if j.state in ("COMPLETED", "FAILED", "CANCELLED"):
                return "", "", 0                              # finished jobs vanish from squeue
            return f"{jid}|{j.state}|0:{j.polls:02d}|{'None' if j.state == 'RUNNING' else '(Priority)'}\n", "", 0
        if c == "sacct":
            if not self.sacct_enabled:
                return "", "Slurm accounting storage is disabled\n", 1
            jid = a[a.index("-j") + 1]
            j = self.jobs.get(jid)
            return (f"{jid}|{j.state}|{j.exit_code}:0|00:0{j.polls}:00\n" if j else ""), "", 0
        if c == "scancel":
            j = self.jobs.get(a[1])
            if j:
                j.state = "CANCELLED"
            return "", "", 0
        return "", f"bash: {c}: command not found\n", 127

    # ---- PBS
    def _pbs(self, a, cwd):
        c = a[0]
        if c in ("sinfo", "sbatch", "squeue", "sacct"):
            return "", f"bash: {c}: command not found\n", 127
        if c == "qstat":
            if a[1:] == ["--version"]:
                return "pbs_version = 2022.1.1\n", "", 0
            if a[1:] == ["-Q"]:
                return ("Queue              Max   Tot Ena Str   Que   Run   Hld   Wat   Trn   Ext Type\n"
                        "---------------- ----- ----- --- --- ----- ----- ----- ----- ----- ----- ----\n"
                        "workq                0     3 yes yes     1     2     0     0     0     0 Exec\n"
                        "gpuq                 0     1 yes yes     0     1     0     0     0     0 Exec\n"), "", 0
            jid = a[-1]
            j = self.jobs.get(jid)
            if j is None:
                return "", f"qstat: Unknown Job Id {jid}\n", 153
            hist = "-x" in a
            if not hist:
                self._advance(j)
            if j.state == "COMPLETED" and not hist:
                return "", f"qstat: {jid} Job has finished, use -x or -H to obtain historical job information\n", 35
            st = {"PENDING": "Q", "RUNNING": "R", "COMPLETED": "F", "CANCELLED": "F"}[j.state]
            ex = f"    Exit_status = {j.exit_code}\n" if st == "F" else ""
            return f"Job Id: {jid}\n    Job_Name = x\n    job_state = {st}\n{ex}", "", 0
        if c == "pbsnodes":
            return "g001\n     state = free\n     resources_available.ngpus = 4\n\nc001\n     state = free\n", "", 0
        if c == "qsub":
            jid = f"{self.next_id}.pbs01"
            self.next_id += 1
            self.jobs[jid] = FakeJob(jid, self.local(cwd))
            return f"{jid}\n", "", 0
        if c == "qdel":
            j = self.jobs.get(a[1])
            if j:
                j.state = "CANCELLED"
            return "", "", 0
        return "", f"bash: {c}: command not found\n", 127

    # ---- fake job progress: writes a real LAMMPS log in three pieces
    def _advance(self, j: FakeJob):
        if j.state in ("COMPLETED", "FAILED", "CANCELLED"):
            return
        j.polls += 1
        lines = self.log_text.splitlines(keepends=True)
        if j.polls == 1:
            j.state = "PENDING"
        elif j.polls == 2:
            j.state = "RUNNING"
            (j.dir / ".molforge_status").write_text("running\n")
            (j.dir / "log.lammps").write_text("".join(lines[: 2 * len(lines) // 3]))
        elif j.polls >= 3:
            (j.dir / "log.lammps").write_text("".join(lines))
            (j.dir / "final.data").write_text("LAMMPS data file (mock)\n")
            (j.dir / ".molforge_exit").write_text(f"{j.exit_code}\n")
            j.state = "COMPLETED" if j.exit_code == 0 else "FAILED"


class _Server(asyncssh.SSHServer):
    def __init__(self, cluster: MockCluster):
        self.c = cluster

    def begin_auth(self, username):
        return True

    def password_auth_supported(self):
        return False                        # like most MFA clusters: password only via keyboard-interactive

    def kbdint_auth_supported(self):
        return True

    def get_kbdint_challenge(self, username, lang, submethods):
        return ("Duo two-factor login", "Enter your password, then a Duo passcode.", "en",
                [("Password: ", False), ("Passcode or option (1-3): ", True)])

    def validate_kbdint_response(self, username, responses):
        ok = list(responses) == [self.c.password, self.c.passcode]
        if ok:
            self.c.kbdint_logins += 1
        return ok

    def public_key_auth_supported(self):
        return True

    def validate_public_key(self, username, key):
        ak = self.c.local(self.c.home) / ".ssh" / "authorized_keys"
        if not ak.exists():
            return False
        body = " ".join(key.export_public_key("openssh").decode().split()[:2])
        return any(" ".join(ln.split()[:2]) == body for ln in ak.read_text().splitlines())


class ScriptedPrompter:
    """Answers like a user would; records every question (never stores the secrets it gives)."""

    def __init__(self, password="secret", passcode="123456", accept_host=True, passphrase=None):
        self.password, self.passcode, self.accept_host, self.passphrase = password, passcode, accept_host, passphrase
        self.host_prompts, self.kbdint_prompts, self.password_prompts = [], [], []

    def confirm_host_key(self, host, port, key_type, fingerprint):
        self.host_prompts.append((host, port, key_type, fingerprint))
        return self.accept_host

    def ask_password(self, user, host, prompt):
        self.password_prompts.append(prompt)
        return self.password

    def ask_kbdint(self, host, name, instructions, prompts):
        self.kbdint_prompts.append([p for p, _echo in prompts])
        return [self.password if "assword" in p else self.passcode for p, _echo in prompts]

    def ask_passphrase(self, key_path):
        return self.passphrase
