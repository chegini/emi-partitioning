# SPDX-License-Identifier: Apache-2.0
from pathlib import Path
src=Path('../geometry.cpp').read_text().split(' auto stats=')[0]
src=src.replace('f.reserve(4LL*m);','f.reserve(4LL*m);')
Path('refine.cpp').write_text('#include <queue>\n#include <fstream>\n#include <chrono>\n'+src+Path('refinement.inc').read_text())
