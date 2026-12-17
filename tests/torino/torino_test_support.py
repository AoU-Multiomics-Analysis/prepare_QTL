"""Run real WDL commands after simulating the two Cromwell localization steps."""
import os
from pathlib import Path
import subprocess

import WDL


class CloudFiles(WDL.StdLib.Base):
    def __init__(self, directory):
        super().__init__("1.0", write_dir=str(directory))
        self.paths = {}

    def _virtualize_filename(self, filename):
        uri = "gs://fixture/call-Coverage/" + Path(filename).name
        self.paths[uri] = filename
        return uri


def run_task(task, values, paths, work, *, localize_lists=True, missing_list=None, mount=None):
    env = WDL.values_from_json(values, task.available_inputs)
    env = WDL.Value.rewrite_env_paths(env, lambda f: str(paths.get(f.value, f.value)))
    stdlib = CloudFiles(work)
    for part in task.command.parts:
        if isinstance(part, WDL.Expr.Placeholder) and "write_lines" in str(part.expr):
            if not isinstance(part.expr.eval(env, stdlib), WDL.Value.File):
                raise AssertionError("Generated lists must remain File values until localization")
    command = task.command.eval(env, stdlib).value
    if localize_lists:
        for uri, path in stdlib.paths.items():
            if missing_list and Path(path).read_text().splitlines() == values[missing_list]:
                continue
            command = command.replace(uri, path)
    # Local Cromwell invokes the system Bash, which may differ from the one on PATH.
    run = ["/bin/bash", "-s"]
    if os.environ.get("TORINO_DOCKER_TEST") == "1":
        image = task.runtime["docker"].literal.value
        mount = mount or work
        run = ["docker", "run", "--rm", "-i", "--network=none", "--user", f"{os.getuid()}:{os.getgid()}",
               "-v", f"{mount}:{mount}", "-w", str(work), image, "bash", "-s"]
    return subprocess.run(run, input=command, text=True, capture_output=True, cwd=work)
