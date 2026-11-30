"""`python` for the user guide's examples (milestone M14b; validation/slurm/m14b_examples.sbatch).

The examples say `python file.py` and `python -m scrustio ...`, as a user with the loader installed
types them. scRust's validation never installs the loader into its env (docs/PLAN.md A2): this runs
the env's Python isolated (-I) with loaders/python/scrustio put first on sys.path, then the script
or module as `python` would.
"""
import os
import runpy
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "loaders", "python", "scrustio"))
args = sys.argv[1:]
if args[:1] == ["-m"] and len(args) >= 2:
    sys.argv = [args[1]] + args[2:]
    runpy.run_module(args[1], run_name="__main__", alter_sys=True)
elif args:
    sys.argv = args
    sys.path.insert(0, os.path.dirname(os.path.abspath(args[0])))
    runpy.run_path(args[0], run_name="__main__")
else:
    sys.exit("pyrun.py: give a script or -m <module>")
