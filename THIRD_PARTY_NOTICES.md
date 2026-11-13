# Third-party notices

Q is distributed under the GNU General Public License v3 (see `LICENSE`). Parts of
it follow methods designed and published as open-source software by other projects.
They are credited here, with their copyright notices and licences.

Q is not affiliated with, sponsored by or endorsed by any of these projects. Their
names are used only to say where a method comes from.

## Hybrid topologies (`--hybrid-topology`)

Files: `src/QligFEP/hybrid_topology.py`, `src/QligFEP/hybrid_mapping.py`.

These files were written for Q: they read and write Q's `.lib`, `.prm` and `.fep`
formats, take the atom mapping from Kartograf and leave the λ path to Q's linear
mixing of the two end states. The rules that define the end states (which atoms are
shared, how dummy atoms are grouped and anchored, which of their bonded terms are
kept) follow the projects below, whose source code was consulted while writing them.

### timemachine (`tmd` mode)

- Project: <https://github.com/proteneer/timemachine>
- File and function names below refer to commit
  `2f6fe1fdb9e667349a5f52b6bedf497f21da85d8` (2025-06-17).
- Followed: the dummy groups and their bond and angle anchors
  (`timemachine/fe/dummy.py`; `find_dummy_groups_and_anchors`,
  `setup_dummy_interactions` and `SingleTopology.combine_masses` in
  `timemachine/fe/single_topology.py`), and the 1.2 Å ring cutoff and chirality filter
  of the core search (`timemachine/fe/atom_mapping.py`).
- Differences: the core comes from Kartograf, not from timemachine's maximum common
  substructure search; one dummy-group assignment is chosen where timemachine
  enumerates the candidates; hydrogens whose X–H bond length changes are unmapped,
  because Q constrains those bonds; timemachine's intermediate-λ treatment is not used.
- Licence: Apache License, Version 2.0. The full text is in
  [`licenses/Apache-2.0.txt`](licenses/Apache-2.0.txt). timemachine's notice:

```
Copyright 2019-2025, Relay Therapeutics

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.
```

### OpenFE (`openfe` mode)

- Project: <https://github.com/OpenFreeEnergy/openfe>
- File and function names below refer to commit
  `2e48f658faa5e8a02da3c33f11dfad4923380e18` (2026-11-10).
- Followed: the end states of `HybridTopologyFactory`
  (`src/openfe/protocols/openmm_rfe/_rfe_utils/relative.py`), in which every bonded
  term of a dummy atom is kept; the mapping checks of `RelativeHybridTopologyProtocol`
  (`src/openfe/protocols/openmm_rfe/hybridtop_protocols.py`); and the unmapping of
  hydrogens whose constrained bond length changes (`_remove_constraints` in
  `src/openfe/protocols/openmm_rfe/_rfe_utils/topologyhelpers.py`).
- Differences: OpenFE's parameter interpolation and its λ schedule are not used.
- Licence: MIT.

```
MIT License

Copyright (c) 2022 OpenFreeEnergy

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### perses

OpenFE's `HybridTopologyFactory` is, in OpenFE's words, "a slightly modified version
of the HybridTopologyFactory code from <https://github.com/choderalab/perses>".

- Licence: MIT.

```
MIT License

Copyright (c) 2015-2017 Chodera lab // Memorial Sloan Kettering Cancer Center

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```
