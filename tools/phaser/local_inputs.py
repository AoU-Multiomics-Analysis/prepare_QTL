"""Check command-time localization before passing files to sequencing tools."""

import os
from pathlib import Path
import re


def local_file(value, role):
    if re.match(r"^[a-zA-Z][a-zA-Z0-9+.-]*://", value):
        raise SystemExit(f"Localization error for {role}. The input is still a URI.")
    path = Path(value)
    if not path.is_file() or not os.access(path, os.R_OK) or not path.stat().st_size:
        raise SystemExit(
            f"Localization error for {role}. File absent, empty or unreadable."
        )
    return path.absolute()


def check_sample(sample):
    # bcftools treats commas, whitespace, a leading caret and a leading dash specially.
    if not re.fullmatch(r"[A-Za-z0-9_.][A-Za-z0-9_.-]*", sample):
        raise SystemExit("Invalid VCF sample ID. Check the allowed characters.")
