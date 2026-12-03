"""Build the fixtures of test_amber14sb_impropers.py. Needs AmberTools (tleap), ParmEd, networkx.

tleap (leaprc.protein.ff14SB) builds ACE-X-NME for every mid-chain residue X of
AMBER14sb.lib and NX-CX for every terminal pair. Two files are written:

- ``peptides.pdb``: all chains, with the residue and atom names of the Q library. Atom names
  are mapped by graph isomorphism, because some hydrogens are named differently.
- ``peptides.impropers.json``: the impropers of tleap's own topologies, as
  ``[i, j, k, l, force constant]`` with PDB serial numbers. Amber's improper is the dihedral
  i-j-k-l with k the central atom.

Residues tleap does not know in ff14SB (ARN) are left out.

Usage: python build_peptides.py path/to/AMBER14sb.lib peptides.pdb
"""
import json, subprocess, sys, tempfile
import parmed
from pathlib import Path
import networkx as nx
import numpy as np
from networkx.algorithms.isomorphism import GraphMatcher

lib_path, out_path = Path(sys.argv[1]), Path(sys.argv[2])

def read_lib(path):
    residues, name, section = {}, None, None
    for line in path.read_text().splitlines():
        s = line.split("!")[0].strip()
        if s.startswith("{"):
            name = s[1:s.index("}")].strip(); residues[name] = {"atoms": [], "bonds": []}; section = None
        elif s.startswith("["):
            section = s.strip("[]").strip()
        elif name and s and not s.startswith("*"):
            f = s.split()
            if section == "atoms": residues[name]["atoms"].append(f[1])
            elif section == "bonds": residues[name]["bonds"].append((f[0], f[1]))
    return residues

def element(name):
    return name.lstrip("0123456789")[0]

lib = read_lib(lib_path)
SKIP = {"ACE", "NHE", "NME", "HOH", "CWT", "SOD", "MAG", "CHL", "ZIN", "CAL", "TPO", "SEP", "POP"}
amino = [r for r in lib if r not in SKIP and not (len(r) in (2, 3) and r.startswith("D") and r[1] in "ACGT")]
mid = [r for r in amino if len(r) == 3]
nterm = [r for r in amino if len(r) == 4 and r[0] == "N" and r[1:] in mid]
cterm = [r for r in amino if len(r) == 4 and r[0] == "C" and r[1:] in mid]
chains = [["ACE", x, "NME"] for x in mid] + [["ACE", "ALA", "NHE"]]
chains += [[n, "C" + n[1:]] for n in nterm if "C" + n[1:] in cterm]
chains += [["NALA", c] for c in cterm if "N" + c[1:] not in nterm]

def tleap(chains, workdir):
    # One tleap run per chain: an unknown residue aborts the run.
    for i, chain in enumerate(chains):
        lines = ["source leaprc.protein.ff14SB", f"u{i} = sequence {{ {' '.join(chain)} }}",
                 f"translate u{i} {{ {25.0 * (i % 8)} {25.0 * (i // 8 % 8)} {25.0 * (i // 64)} }}",
                 f"savepdb u{i} u{i}.pdb", f"saveamberparm u{i} u{i}.prmtop u{i}.rst7", "quit\n"]
        (workdir / "leap.in").write_text("\n".join(lines))
        subprocess.run(["tleap", "-f", "leap.in"], cwd=workdir, capture_output=True, text=True)

def read_pdb(path):
    residues = []
    for line in path.read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")): continue
        key = line[22:27]
        if not residues or residues[-1]["key"] != key: residues.append({"key": key, "atoms": []})
        residues[-1]["atoms"].append((line[12:16].strip(), line[76:78].strip() or element(line[12:16].strip()),
                                      np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return residues

def geometric_graph(atoms):
    g = nx.Graph()
    for i, (name, el, _) in enumerate(atoms): g.add_node(i, el=el)
    for i in range(len(atoms)):
        for j in range(i):
            d = np.linalg.norm(atoms[i][2] - atoms[j][2])
            pair = {atoms[i][1], atoms[j][1]}
            limit = (1.45 if "S" in pair else 1.25) if "H" in pair else (2.2 if "S" in pair else 1.65)
            if d < limit and pair != {"H"}: g.add_edge(i, j)
    return g

out, serial, resnum, skipped, reference = [], 0, 0, [], []
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    log = tleap(chains, tmp)
    for i, chain in enumerate(chains):
        pdb = tmp / f"u{i}.pdb"
        if not pdb.exists() or not pdb.read_text().strip():
            skipped.append("-".join(chain)); continue
        residues = read_pdb(pdb)
        assert len(residues) == len(chain), (chain, len(residues))
        block, offset, q_serial = [], 0, {}
        for qname, residue in zip(chain, residues):
            target = nx.Graph()
            for a in lib[qname]["atoms"]: target.add_node(a, el=element(a))
            target.add_edges_from(lib[qname]["bonds"])
            source = geometric_graph(residue["atoms"])
            # Prefer the mapping that keeps the most names, so heavy atoms keep theirs.
            best, score = None, -1
            for n, mapping in enumerate(GraphMatcher(source, target, node_match=lambda a, b: a["el"] == b["el"]).isomorphisms_iter()):
                kept = sum(residue["atoms"][k][0] == v for k, v in mapping.items())
                if kept > score: best, score = mapping, kept
                if n > 2000: break
            if best is None:
                block = None; skipped.append(f"{'-'.join(chain)} ({qname}: no isomorphism)"); break
            resnum_local = len(block)
            block.append((qname, [(best[k], residue["atoms"][k][2], offset + k) for k in range(len(residue["atoms"]))]))
            offset += len(residue["atoms"])
        if block is None: continue
        for qname, atoms in block:
            resnum += 1
            order = {a: n for n, a in enumerate(lib[qname]["atoms"])}
            for name, xyz, leap_index in sorted(atoms, key=lambda t: order[t[0]]):
                serial += 1
                q_serial[leap_index] = serial
                out.append(f"ATOM  {serial:5d} {name:<4s} {qname:<4s}{resnum:5d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}")
        out.append("TER")
        # Amber's own impropers for this chain: the dihedral i-j-k-l has k as the central atom
        # and j-k as its axis.
        for d in parmed.load_file(str(tmp / f"u{i}.prmtop")).dihedrals:
            if d.improper:
                assert d.type.per == 2 and abs(d.type.phase - 180) < 1e-2, (d.type.per, d.type.phase)
                quartet = [q_serial[a.idx] for a in (d.atom1, d.atom2, d.atom3, d.atom4)]
                reference.append([*quartet, round(d.type.phi_k, 4)])
out_path.write_text("\n".join(out) + "\nEND\n")
out_path.with_suffix(".impropers.json").write_text(json.dumps(sorted(reference)))
print(f"{len(chains) - len(skipped)} chains, {resnum} residues, {serial} atoms -> {out_path}")
print("skipped:", skipped)
