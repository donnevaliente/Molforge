"""A job scheduler: IBM Spectrum LSF (bsub, bjobs, bkill).

An example of the ``Backend`` interface, written from LSF's documented commands and output; it has not been run on
an LSF cluster. The job script template keeps MolForge's own steps (environment, diagnostics, exit markers), so Import
results reads an LSF job like any other.
"""
from __future__ import annotations

import re
import shlex

from molforge.api import Backend, walltime

# the states of `bjobs -o stat`
_STATE = {"PEND": "pending", "PSUSP": "pending", "WAIT": "pending", "RUN": "running", "USUSP": "running",
          "SSUSP": "running", "DONE": "completed", "EXIT": "failed", "ZOMBI": "failed", "UNKWN": "unknown"}

TEMPLATE = '#!/bin/bash\n# MolForge job script (LSF, from the example plugin). Rendered from the cluster profile \'{{ profile.alias }}\'.\n# Edit freely before submitting; after submission this snapshot is hash-locked (ADR-0010).\n#BSUB -J {{ job_name }}\n{% if res.partition %}#BSUB -q {{ res.partition }}\n{% endif %}{% if res.account %}#BSUB -P {{ res.account }}\n{% endif %}#BSUB -n {{ res.ntasks }}\n{% if res.gpus %}#BSUB -gpu "num={{ res.gpus }}"\n{% endif %}{% if res.mem_mb %}#BSUB -R "rusage[mem={{ res.mem_mb }}]"\n{% endif %}#BSUB -W {{ \'%d:%02d\' % (res.walltime_min // 60, res.walltime_min % 60) }}\n#BSUB -o lsf-%J.out\n{% for line in res.extra %}{{ line }}\n{% endfor %}\ncd "${LS_SUBCWD:-$PWD}"\n{% if uses_module %}# A batch job is not always a login shell: make sure the `module` command exists before using it.\nif ! type module >/dev/null 2>&1; then\n    [ -r /etc/profile ] && . /etc/profile\nfi\n{% endif %}{% if module_lines %}# LAMMPS environment \'{{ env_name }}\'\n{% endif %}{% for m in module_lines %}{{ m }}\n{% endfor %}{% if diagnostics %}# Diagnostics that MolForge reads back (Import results / fetch): what was loaded on this node, and\n# what this LAMMPS build contains. Failures here never stop the job.\n{ date; hostname; echo "exe: $(command -v {{ exe }})"; module list 2>&1; {% if res.gpus %}nvidia-smi 2>&1; {% endif %}} > molforge_env.txt 2>&1\nif command -v timeout >/dev/null 2>&1; then timeout 120 {{ help_command }}; else {{ help_command }}; fi > molforge_lmp_help.txt 2>&1   # no timeout on macOS\n{% if conda_prefix %}conda env export -p "{{ conda_prefix }}" > molforge_conda_env.yml 2>&1 || true\n{% endif %}{% endif %}set -u                                # after module loads: module scripts may use unset variables\nexport OMP_NUM_THREADS={{ res.cpus_per_task }}\n# .molforge_status says how the job ended, never just "running" (the exit marker stays the authority)\ntrap \'echo 143 > .molforge_exit; echo "failed: terminated by the scheduler (wall time or cancel)" > .molforge_status; exit 143\' TERM\necho running > .molforge_status\nmolforge_start=$(date +%s)\n{% for c in pre_commands %}{{ c }} || { rc=$?; echo "$rc" > .molforge_exit; echo "failed: exit code $rc before LAMMPS started" > .molforge_status; exit $rc; }\n{% endfor %}{{ run_command }}\nrc=$?\necho $(( $(date +%s) - molforge_start )) > .molforge_elapsed   # seconds: the whole job, the steps before LAMMPS too\necho "$rc" > .molforge_exit          # exit-code marker: status survives when the scheduler forgets the job\nif [ "$rc" -eq 0 ]; then echo completed > .molforge_status; else echo "failed: exit code $rc" > .molforge_status; fi\nexit $rc\n'


class Lsf(Backend):
    molforge_api = "1.0"
    name = "lsf"
    label = "LSF (example plugin)"
    script_name = "job.lsf"
    submit_exe = "bsub"
    directive = "#BSUB"
    workdir_var = "LS_SUBCWD"
    output_globs = ("lsf-*.out",)
    template = TEMPLATE

    def account_directive(self, account):
        return f"#BSUB -P {account}"

    def bundle_submit(self):
        # bsub prints "Job <12345> is submitted to queue <normal>."
        return ('out=$(bsub ${1:+-P "$1"} < job.lsf)\n'
                r"""id=$(echo "$out" | sed -n 's/^Job <\([0-9]*\)>.*/\1/p')""", "bjobs $id")

    def queue_command(self, user):
        return f"bjobs -u {user}"

    def qm_header(self, name, res):
        h, m = divmod(int(res.walltime_min), 60)
        return [f"#BSUB -J {name}", *([f"#BSUB -q {res.partition}"] if res.partition else []),
                *([f"#BSUB -P {res.account}"] if res.account else []), f"#BSUB -n {res.ntasks}",
                '#BSUB -R "span[hosts=1]"', *([f'#BSUB -gpu "num={res.gpus}"'] if res.gpus else []),
                f"#BSUB -W {h}:{m:02d}", "#BSUB -o lsf-%J.out"]

    def submit_command(self, remote_dir):
        return f"cd {shlex.quote(str(remote_dir))} && bsub < {self.script_name}"

    def parse_submit(self, stdout):
        m = re.search(r"Job <(\d+)> is submitted", stdout)
        if not m:
            raise RuntimeError(f"could not read the job id from bsub output: {stdout.strip()[:200]}")
        return m.group(1)

    def status_commands(self, job_id):
        q = shlex.quote(job_id)
        return [f"""bjobs -noheader -o "jobid stat run_time exit_code delimiter='|'" {q}"""]

    def parse_status(self, i, stdout):
        for ln in stdout.splitlines():
            f = ln.strip().split("|")
            if len(f) < 2 or not f[0].strip().isdigit():
                continue
            state = f[1].strip().upper()
            info = {"scheduler_state": state, "elapsed": f[2].strip() if len(f) > 2 else ""}
            if len(f) > 3 and f[3].strip() not in ("", "-"):
                info["exit_code"] = f[3].strip()
            return _STATE.get(state, "unknown"), info
        return None

    def cancel_command(self, job_id):
        return f"bkill {shlex.quote(job_id)}"


__all__ = ["Lsf", "walltime"]
