"""Make the repository root and checks/ importable without installing anything."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
for p in (ROOT, ROOT / "checks"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
