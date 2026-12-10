"""Fetch the third-party likelihood data into DESI/ (git-ignored).

Kept as a script rather than a shell one-liner because the packages_path has a space in
it on some checkouts and the quoting is not worth the risk.

Run: .venv/Scripts/python.exe scripts/install_likelihood_data.py
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

PACKAGES = os.path.join(ROOT, "DESI")


def main():
    from cobaya.install import install

    os.makedirs(PACKAGES, exist_ok=True)
    info = {"likelihood": {"sn.pantheonplusshoes": None, "bao.desi_dr2": None}}
    ok = install(info, path=PACKAGES, force=False, debug=False)
    print("install returned: %r" % (ok,))
    print("packages_path: %s" % PACKAGES)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
