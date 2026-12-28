"""Finite elements with gmsh and CalculiX from the FreeCAD bundle. Units: mm, N, MPa.

A STEP solid becomes second-order tetrahedra. Loaded and fixed faces are rigid bodies, or forces are
put straight on the nodes.
"""
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

FREECAD_BIN = Path(os.environ.get('FREECAD_BIN', '/Applications/FreeCAD.app/Contents/Resources/bin'))
TITANIUM = dict(E=113800., nu=.342, yield_mpa=830.)          # Ti-6Al-4V, annealed


@dataclass
class RigidLoad:
    """Force and moment on a rigid set of nodes, applied at their centre."""
    nodes: np.ndarray
    force: tuple
    moment: tuple = (0., 0., 0.)


@dataclass
class NodalLoad:
    """The same total force spread evenly over a set of nodes."""
    nodes: np.ndarray
    force: tuple


@dataclass
class Result:
    mises: np.ndarray
    displacement: np.ndarray = field(repr=False)


def available():
    return (FREECAD_BIN / 'ccx').exists() and (FREECAD_BIN / 'gmsh').exists()


def mesh(step, name, size, fine=(), threads=4):
    """STEP -> nodes (n, 3) and ten-node tetrahedra (m, 10).

    fine = [(x, y, z, radius, element size)] refines the mesh inside spheres.
    """
    geo, inp = Path(f'{name}.geo'), Path(f'{name}.inp')
    lines = ['SetFactory("OpenCASCADE");', f'Merge "{Path(step).resolve()}";', 'Coherence;',
             f'Mesh.CharacteristicLengthMax = {size};', f'Mesh.CharacteristicLengthMin = {size / 6};',
             'Mesh.ElementOrder = 2;', 'Mesh.SecondOrderLinear = 1;', 'Mesh.Optimize = 1;', 'Mesh.OptimizeNetgen = 1;']
    for i, (x, y, z, radius, inside) in enumerate(fine, 1):
        values = dict(XCenter=x, YCenter=y, ZCenter=z, Radius=radius, VIn=inside, VOut=size)
        lines += [f'Field[{i}] = Ball;', *[f'Field[{i}].{k} = {v};' for k, v in values.items()]]
    if fine:
        last = len(fine) + 1
        lines += [f'Field[{last}] = Min;', f'Field[{last}].FieldsList = {{{",".join(map(str, range(1, last)))}}};',
                  f'Background Field = {last};']
    lines += ['Physical Volume("V") = Volume{:};', 'Mesh.SaveAll = 0;']
    geo.write_text('\n'.join(lines) + '\n')
    inp.unlink(missing_ok=True)
    run = subprocess.run([FREECAD_BIN / 'gmsh', geo, '-3', '-format', 'inp', '-o', inp, '-nt', str(threads)],
                         capture_output=True, text=True)
    assert inp.exists(), (run.stdout + run.stderr)[-2000:]

    nodes, elements, section = {}, [], None
    for line in inp.read_text().splitlines():
        if line.startswith('*'):
            keyword = line.upper()
            section = 'nodes' if keyword.startswith('*NODE') else 'elements' if 'C3D10' in keyword else None
            continue
        values = [v for v in line.split(',') if v.strip()]
        if section == 'nodes' and values:
            nodes[int(values[0])] = [float(v) for v in values[1:4]]
        elif section == 'elements' and values:
            elements.append([int(v) for v in values[1:11]])
    ids = sorted(nodes)
    index = {node: i for i, node in enumerate(ids)}
    return np.array([nodes[i] for i in ids]), np.array([[index[n] for n in e] for e in elements])


def solve(nodes, elements, name, fixed, loads, material=TITANIUM, threads=4):
    """Linear static analysis. `fixed` is a set of nodes held as a rigid, clamped body."""
    name = Path(name)
    deck = ['*NODE'] + [f'{i},{x:.6f},{y:.6f},{z:.6f}' for i, (x, y, z) in enumerate(nodes, 1)]
    count, rigid = len(nodes), []

    def rigid_body(members):
        """Two extra nodes in the centre of the set: one carries the shift, the other the rotation."""
        nonlocal count
        count += 2
        x, y, z = nodes[members].mean(0)
        deck.extend(f'{n},{x:.6f},{y:.6f},{z:.6f}' for n in (count - 1, count))
        rigid.append((members, count - 1, count))
        return count - 1, count

    clamp = rigid_body(fixed)
    handles = [rigid_body(load.nodes) if isinstance(load, RigidLoad) else None for load in loads]
    deck += ['*ELEMENT,TYPE=C3D10,ELSET=ALL']
    deck += [f'{i},' + ','.join(str(n + 1) for n in e) for i, e in enumerate(elements, 1)]
    for i, (members, shift, turn) in enumerate(rigid):
        deck.append(f'*NSET,NSET=RIGID{i}')
        deck += [','.join(str(n + 1) for n in members[j:j + 12]) for j in range(0, len(members), 12)]
        deck.append(f'*RIGID BODY,NSET=RIGID{i},REF NODE={shift},ROT NODE={turn}')
    deck += ['*MATERIAL,NAME=METAL', '*ELASTIC', f'{material["E"]},{material["nu"]}',
             '*SOLID SECTION,ELSET=ALL,MATERIAL=METAL', '*STEP', '*STATIC,SOLVER=SPOOLES', '*BOUNDARY']
    deck += [f'{node},1,3,0.' for node in clamp] + ['*CLOAD']

    def push(node, vector):
        deck.extend(f'{node},{axis},{value:.6g}' for axis, value in enumerate(vector, 1) if value)

    for handle, load in zip(handles, loads):
        if handle:
            push(handle[0], load.force)
            push(handle[1], load.moment)
        else:
            for node in load.nodes:
                push(node + 1, np.asarray(load.force) / len(load.nodes))
    deck += ['*NODE FILE', 'U', '*EL FILE', 'S', '*END STEP']
    name.with_suffix('.inp').write_text('\n'.join(deck) + '\n')
    environment = {**os.environ, 'OMP_NUM_THREADS': str(threads), 'CCX_NPROC_EQUATION_SOLVER': str(threads)}
    run = subprocess.run([FREECAD_BIN / 'ccx', '-i', name.name], cwd=name.parent, capture_output=True, text=True,
                         env=environment)
    assert 'Job finished' in run.stdout, run.stdout[-3000:]
    displacement, stress = read_frd(name.with_suffix('.frd'), count)
    return Result(von_mises(stress)[:len(nodes)], displacement[:len(nodes)])


def read_frd(path, count):
    """Displacements and stresses at the nodes from a CalculiX result file."""
    values = dict(DISP=np.zeros((count, 3)), STRESS=np.zeros((count, 6)))
    block = None
    with open(path) as file:
        for line in file:
            if line.startswith(' -4'):
                block = values.get(line.split()[1])
            elif line.startswith(' -3'):
                block = None
            elif line.startswith(' -1') and block is not None:
                node = int(line[3:13]) - 1
                if node < count:
                    row = [float(line[13 + 12 * k:25 + 12 * k]) for k in range((len(line.rstrip()) - 13) // 12)]
                    block[node] = row[:block.shape[1]]
    return values['DISP'], values['STRESS']


def von_mises(stress):
    sx, sy, sz, txy, tyz, tzx = stress.T
    return np.sqrt(((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) / 2 + 3 * (txy ** 2 + tyz ** 2 + tzx ** 2))
