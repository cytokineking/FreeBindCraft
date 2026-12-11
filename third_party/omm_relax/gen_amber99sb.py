"""Writes omm/relax/amber99sb.inc: amber99sb (OpenMM's amber99sb.xml, the force field AlphaFold2's relax uses) and
OpenMM's hydrogen definitions, as tables omm's relax instantiates per residue - so no force-field matching is redone
in C++.

  python omm/relax/gen_amber99sb.py            (needs openmm; ~/.venv-af2relax has it)

Every protein template of amber99sb is parameterised by OpenMM itself, in short peptides: a middle residue as
NALA-X-CALA and NALA-X-CPRO, an N-terminal one as NX-CALA and NX-CPRO, a C-terminal one as NALA-CX (a CYX with a second
chain's CYX through the disulfide). Each bond, constraint, angle and torsion of the System is given to one residue -
a bond to its first residue, an angle to its middle atom's, a torsion to its second atom's - and written relative to it:
(offset, atom name), offset -1, 0 or +1. A residue's terms are the union over its contexts (the proline context adds
the terms through a following proline's CD); instantiated where every named atom exists. The terms between two
disulfide-bonded CYX residues are written apart (side 0 or 1). Nonbonded parameters per template atom; the exceptions
(1-2, 1-3 excluded, 1-4 scaled 0.833333 / 0.5) are rebuilt from the bonds, as createSystem does.
"""
import os
import openmm as mm, openmm.app as app, openmm.unit as unit
from openmm.app import element as elem

FF = app.ForceField('amber99sb.xml')
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'amber99sb.inc')
STD = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HID', 'HIE', 'HIP', 'ILE', 'LEU', 'LYS', 'MET', 'PHE',
       'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'CYX']
EXTRA = ['ASH', 'GLH', 'LYN']          # (middle only: amber99sb has no terminal forms of these; CYM is not reached at pH 7)
BASE = {'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'CYM': 'CYS', 'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS'}


TEMPLATES = os.path.join(os.path.dirname(app.__file__), '..', '..', 'pdbfixer', 'templates')


def heavy(rn):
    """a residue's heavy atoms as PDBFixer's template has them (names as AlphaFold writes them), with its positions"""
    t = app.PDBFile(os.path.join(TEMPLATES, rn + '.pdb'))
    return [(a.name, a.element, t.positions[a.index]) for a in t.topology.atoms() if a.element != elem.hydrogen]


def build(chains, disulfides=()):
    """chains: lists of (residue name, variant or None); disulfides: ((chain, residue), (chain, residue)) pairs. The
    peptides as the relax's cleaning leaves them - PDB-named heavy atoms, an OXT on each chain's last residue, the
    hydrogens Modeller adds for the variants named - and the System amber99sb makes of them (templates matched by
    OpenMM, as in the relax)"""
    top = app.Topology(); pos = []; variants = []
    for ci, ch in enumerate(chains):
        c = top.addChain()
        for ri, (rn, var) in enumerate(ch):
            r = top.addResidue(rn, c)
            shift = mm.Vec3(0.5 * ri, 2.0 * ci, 0) * unit.nanometer
            for name, el, x in heavy(rn):
                top.addAtom(name, el, r); pos.append(x + shift)
            if ri == len(ch) - 1:
                top.addAtom('OXT', elem.oxygen, r); pos.append(mm.Vec3(0.5 * ri + 0.2, 2.0 * ci, 0.1) * unit.nanometer)
            variants.append(var)
    top.createStandardBonds()
    rl = [list(c.residues()) for c in top.chains()]
    for (ca, ra), (cb, rb) in disulfides:
        sa = [a for a in rl[ca][ra].atoms() if a.name == 'SG'][0]; sb = [a for a in rl[cb][rb].atoms() if a.name == 'SG'][0]
        top.addBond(sa, sb)
    m = app.Modeller(top, unit.Quantity([p.value_in_unit(unit.nanometer) for p in pos], unit.nanometer))
    m.addHydrogens(variants=variants)
    top = m.topology
    sysm = FF.createSystem(top, nonbondedMethod=app.NoCutoff, constraints=app.HBonds, removeCMMotion=False)
    return top, sysm, [list(c.residues()) for c in top.chains()]


def terms(top, sysm):
    atoms = list(top.atoms())
    out = []
    for f in sysm.getForces():
        if isinstance(f, mm.HarmonicBondForce):
            for k in range(f.getNumBonds()):
                i, j, r0, kk = f.getBondParameters(k); out.append(('BOND', (i, j), (r0._value, kk._value)))
        elif isinstance(f, mm.HarmonicAngleForce):
            for k in range(f.getNumAngles()):
                i, j, l, th, kk = f.getAngleParameters(k); out.append(('ANGLE', (i, j, l), (th._value, kk._value)))
        elif isinstance(f, mm.PeriodicTorsionForce):
            bonded = set()
            for b in top.bonds(): bonded.add((b[0].index, b[1].index)); bonded.add((b[1].index, b[0].index))
            for k in range(f.getNumTorsions()):
                i, j, l, m, per, ph, kk = f.getTorsionParameters(k)
                # an improper: the third atom bonded to the other three (OpenMM writes it (a1, a2, centre, a4), with a1
                # and a2 swapped by atom index when they are the same element - which C++ redoes on the real indices)
                imp = (l, i) in bonded and (l, j) in bonded and (l, m) in bonded
                out.append(('IMPR' if imp else 'TORS', (i, j, l, m), (per, ph._value, kk._value)))
    for k in range(sysm.getNumConstraints()):
        i, j, d = sysm.getConstraintParameters(k); out.append(('CONS', (i, j), (d._value,)))
    return atoms, out


def owner(kind, idx):
    return None


def residue_terms(chains, centre, disulfides=(), partner=None):
    """terms owned by residue `centre` = (chain, index): rows (kind, ((offset, name), ...), params); with a partner (a
    disulfide's other CYX), the terms with atoms of both, as ((side, name), ...)"""
    top, sysm, rl = build(chains, disulfides)
    atoms, ts = terms(top, sysm)
    pos = {}
    for ci, ch in enumerate(rl):
        for ri, r in enumerate(ch):
            for a in r.atoms(): pos[a.index] = (ci, ri, a.name)
    own, cross = set(), set()
    for kind, idx, par in ts:
        if kind == 'IMPR': continue     # (redone in C++ from the improper definitions, on the real atom order)
        loc = [pos[i] for i in idx]
        if partner is not None and any((c, r) == centre for c, r, _ in loc) and any((c, r) == partner for c, r, _ in loc):
            if all((c, r) in (centre, partner) for c, r, _ in loc):
                cross.add((kind, tuple((0 if (c, r) == centre else 1, n) for c, r, n in loc), par)); continue
            raise SystemExit(f'a disulfide term reaching past its two residues: {kind} {loc}')
        if kind in ('BOND', 'CONS'):
            o = min(loc, key=lambda x: (x[0], x[1]))
        else:
            o = loc[1]
        if (o[0], o[1]) != centre: continue
        rel = []
        for c, r, n in loc:
            if c != centre[0]: raise SystemExit(f'a term of {chains} owned by {centre} reaching another chain: {kind} {loc}')
            d = r - centre[1]
            if abs(d) > 1: raise SystemExit(f'a term reaching two residues away: {kind} {loc}')
            rel.append((d, n))
        own.add((kind, tuple(rel), par))
    nb = [f for f in sysm.getForces() if isinstance(f, mm.NonbondedForce)][0]
    res = rl[centre[0]][centre[1]]
    tmpl = FF.getMatchingTemplates(top)[res.index]
    bto = [set() for _ in top.atoms()]
    for b in top.bonds(): bto[b[0].index].add(b[1].index); bto[b[1].index].add(b[0].index)
    try:
        from openmm.app.internal import compiled; matcher = compiled.matchResidueToTemplate
    except ImportError:
        matcher = app.forcefield._matchResidue
    match = matcher(res, tmpl, [sorted(x) for x in bto], False)
    atomsc = []
    for k, a in enumerate(res.atoms()):
        q, s, e = nb.getParticleParameters(a.index)
        cls = FF._atomTypes[tmpl.atoms[match[k]].type].atomClass
        atomsc.append((a.name, a.element.symbol, cls, q._value, s._value, e._value, sysm.getParticleMass(a.index)._value))
    return atomsc, own, cross


RESNAME = {'HID': ('HIS', 'HID'), 'HIE': ('HIS', 'HIE'), 'HIP': ('HIS', 'HIP'), 'CYX': ('CYS', 'CYX'), 'CYS': ('CYS', 'CYS'),
           'ASH': ('ASP', 'ASH'), 'ASP': ('ASP', 'ASP'), 'GLH': ('GLU', 'GLH'), 'GLU': ('GLU', 'GLU'), 'LYN': ('LYS', 'LYN'),
           'LYS': ('LYS', 'LYS')}
ALA, PRO = ('ALA', None), ('PRO', None)
rows = []
cys = {}
for name in STD + EXTRA:
    rv = RESNAME.get(name, (name, None))
    for state in 'MNC':
        if name in EXTRA and state != 'M': continue
        ctxs = {'M': [([ALA, rv, ALA], (0, 1)), ([ALA, rv, PRO], (0, 1))],
                'N': [([rv, ALA], (0, 0)), ([rv, PRO], (0, 0))],
                'C': [([ALA, rv], (0, 1))]}[state]
        atoms = None; per = []; cross = set()
        for ch, centre in ctxs:
            if name == 'CYX':   # a CYX needs its partner: a second chain ALA-CYX-ALA through the disulfide
                chains = [ch, [ALA, ('CYS', 'CYX'), ALA]]
                a, o, x = residue_terms(chains, centre, disulfides=[(centre, (1, 1))], partner=(1, 1))
                cross |= x
            else:
                a, o, x = residue_terms([ch], centre)
            atoms = atoms or a; per.append(o)
        # each term tagged by the next residue it holds for: '*' any, 'A' not a proline, 'P' a proline (OpenMM orders an
        # improper's atoms by their types, so the one at C, through the next N, comes out ordered differently before a
        # proline: the union would hold it twice)
        if len(per) == 2:
            own = [(t, '*') for t in per[0] & per[1]] + [(t, 'A') for t in per[0] - per[1]] + [(t, 'P') for t in per[1] - per[0]]
        else:
            own = [(t, '*') for t in per[0]]
        rows.append((name, state, atoms, sorted(own)))
        if cross: cys[state] = sorted(cross)

# PDBFixer's soft force field (pdbfixer/soft.xml), the terms through each C-terminal residue's OXT: how addMissingAtoms
# moves the OXT it adds (everything else fixed) - in a heavy-atom dipeptide as PDBFixer's own system is
import pdbfixer
SOFT = app.ForceField(os.path.join(os.path.dirname(pdbfixer.__file__), 'soft.xml'))
oxt = []
for name in ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER',
             'THR', 'TRP', 'TYR', 'VAL']:
    top = app.Topology(); c = top.addChain(); pos = []
    for ri, rn in enumerate(['ALA', name]):
        r = top.addResidue(rn, c)
        for an, el, x in heavy(rn): top.addAtom(an, el, r); pos.append(x)
    top.addAtom('OXT', elem.oxygen, r)
    top.createStandardBonds()
    sysm = SOFT.createSystem(top)
    atoms = list(top.atoms()); ox = [a.index for a in atoms if a.name == 'OXT'][0]
    rel = lambda i: (atoms[i].residue.index - 1, atoms[i].name)
    for kind, idx, par in terms(top, sysm)[1]:
        if ox in idx: oxt.append((name, kind, tuple(rel(i) for i in idx), par))

# hydrogen definitions (OpenMM's hydrogens.xml, as Modeller reads them) for the protein residues
app.Modeller._loadStandardHydrogenDefinitions()
hyd = []
for rn in ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER',
           'THR', 'TRP', 'TYR', 'VAL']:
    d = app.Modeller._residueHydrogens[rn]
    for h in d.hydrogens:
        hyd.append((rn, h.name, h.parent, h.maxph, ','.join(h.variants) if h.variants else '-', h.terminal or '-'))

with open(OUT, 'w') as f:
    f.write('// Generated by omm/relax/gen_amber99sb.py from OpenMM %s (amber99sb.xml, hydrogens.xml) - do not edit.\n' % mm.__version__)
    f.write('static const char* AMBER99SB_TABLE = R"TAB(\n')
    for name, state, atoms, own in rows:
        f.write(f'VAR {name} {state} {len(atoms)} {len(own)}\n')
        for a in atoms: f.write('A %s %s %s %.10g %.10g %.10g %.10g\n' % a)
        for (kind, rel, par), nxt in own:
            f.write(kind + ' ' + nxt + ' ' + ' '.join(f'{d} {n}' for d, n in rel) + ' ' + ' '.join('%.10g' % p for p in par) + '\n')
    for state, cross in cys.items():
        f.write(f'SSBOND {state} {len(cross)}\n')
        for kind, rel, par in cross:
            f.write(kind + ' * ' + ' '.join(f'{d} {n}' for d, n in rel) + ' ' + ' '.join('%.10g' % p for p in par) + '\n')
    import xml.etree.ElementTree as ET
    xmlf = os.path.join(os.path.dirname(app.__file__), 'data', 'amber99sb.xml')
    for im in ET.parse(xmlf).getroot().find('PeriodicTorsionForce').findall('Improper'):
        cl = [im.attrib.get(f'class{k}', '') for k in range(1, 5)]
        terms = []; k = 1
        while f'periodicity{k}' in im.attrib: terms.append((im.attrib[f'periodicity{k}'], im.attrib[f'phase{k}'], im.attrib[f'k{k}'])); k += 1
        f.write('IMPDEF ' + ' '.join(c if c else '*' for c in cl) + f' {len(terms)} ' + ' '.join(' '.join(t) for t in terms) + '\n')
    for h in hyd: f.write('H %s %s %s %.10g %s %s\n' % h)
    for name, kind, rel, par in oxt:
        f.write('OXTSOFT ' + name + ' ' + kind + ' * ' + ' '.join(f'{d} {n}' for d, n in rel) + ' ' + ' '.join('%.10g' % p for p in par) + '\n')
    f.write(')TAB";\n')
print(f'{len(rows)} residue variants, {sum(len(r[3]) for r in rows)} terms, {sum(len(c) for c in cys.values())} disulfide terms, {len(hyd)} hydrogen definitions -> {OUT}')
