"""Makes finddel/naming.py importable from a bench script: `import _naming as naming`.

The scorers of the regression harness run from a frozen copy (<tag>/.harness/bench/) with the ARM's code snapshot on
PYTHONPATH, and the snapshot may be a commit from before the rename (the package still has the old name and no naming module). The module
is stdlib only, so it is loaded by file path: from the repo beside this file, or from the copy the harness freezes
next to the scorers as naming_frozen.py. One module knows the old name (finddel/naming.py); this shim only finds it.
"""
import importlib.util
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
for _path in (os.path.join(_HERE, "..", "finddel", "naming.py"), os.path.join(_HERE, "naming_frozen.py")):
    if os.path.exists(_path):
        _spec = importlib.util.spec_from_file_location("finddel_naming", _path)
        _mod = importlib.util.module_from_spec(_spec)
        sys.modules["finddel_naming"] = _mod
        _spec.loader.exec_module(_mod)
        sys.modules[__name__] = _mod        # `import _naming as naming` is the module itself
        break
else:
    raise ImportError("finddel/naming.py not found beside bench/ and no naming_frozen.py in the harness copy")
