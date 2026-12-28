"""Studio renders of a built design. Runs inside Blender, reads build/<design>/viewer/model.json.

  blender -b --factory-startup -P render/scene.py -- <shot> [samples] [width]

Shots: hero, hinge, exploded, layers, mould, flexion (an animation, one PNG per frame).
Images go to build/<design>/render/. Screen positions of the labels of the exploded view are saved
next to it; render/publish.py adds the labels and makes the files for the documentation.
"""
import base64
import json
import math
import os
import sys
from pathlib import Path

import bpy
import numpy as np
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Matrix, Vector

ROOT = Path(__file__).resolve().parent.parent
DESIGN = os.environ.get('DESIGN', 'kh-s17')
BUILD = ROOT / 'build' / DESIGN
SCALE = .01                                          # 1 Blender unit is 100 mm
# x back, y up, z across the leg -> Blender axes with z up
TO_BLENDER = Matrix(((1, 0, 0, 0), (0, 0, -1, 0), (0, 1, 0, 0), (0, 0, 0, 1))) @ Matrix.Scale(SCALE, 4)
BACKDROP = (.90, .91, .92)

# colour, metallic, roughness, clear coat
LOOKS = dict(titanium=((.56, .54, .50), 1, .34, 0), steel=((.40, .42, .46), 1, .28, 0),
             fastener=((.72, .72, .70), 1, .2, 0), washer=((.80, .77, .68), 0, .5, 0),
             cover=((.030, .034, .040), 0, .42, 0), carbon=((.02, .022, .024), 0, .36, 1),
             lining=((.40, .62, .035), 0, .75, 0), pad=((.40, .62, .035), 0, .65, 0),
             tape=((.02, .02, .022), 0, .9, 0), mould=((.16, .27, .40), 0, .5, 0),
             leg=((.62, .44, .34), 0, .6, 0))
CLOTH_TOW_MM = 2.2


# --- materials ---------------------------------------------------------------------------------

def material(kind):
    if kind in bpy.data.materials:
        return bpy.data.materials[kind]
    color, metallic, roughness, coat = LOOKS[kind]
    out = bpy.data.materials.new(kind)
    out.use_nodes = True
    shader = out.node_tree.nodes['Principled BSDF']
    for name, value in (('Base Color', (*color, 1)), ('Metallic', metallic), ('Roughness', roughness),
                        ('Coat Weight', coat), ('Coat Roughness', .08)):
        shader.inputs[name].default_value = value
    if kind == 'carbon':
        weave(out.node_tree, shader)
    if kind in ('titanium', 'steel', 'cover'):
        round_edges(out.node_tree, shader)
    return out


def round_edges(tree, shader):
    """Soft highlights on the edges of flat parts, without extra geometry."""
    bevel = tree.nodes.new('ShaderNodeBevel')
    bevel.inputs['Radius'].default_value = .004
    tree.links.new(bevel.outputs[0], shader.inputs['Normal'])


def weave(tree, shader):
    """2/2 twill computed from the unrolled position on the cuff (vertex attribute 'cloth')."""
    def math_node(operation, *values):
        node = tree.nodes.new('ShaderNodeMath')
        node.operation = operation
        for socket, value in zip(node.inputs, values):
            if isinstance(value, (int, float)):
                socket.default_value = value
            else:
                tree.links.new(value, socket)
        return node.outputs[0]

    attribute, split = tree.nodes.new('ShaderNodeAttribute'), tree.nodes.new('ShaderNodeSeparateXYZ')
    attribute.attribute_name = 'cloth'
    tree.links.new(attribute.outputs['Vector'], split.inputs[0])
    u, v = (math_node('DIVIDE', split.outputs[i], CLOTH_TOW_MM) for i in (0, 1))
    step = math_node('FLOORED_MODULO', math_node('ADD', math_node('FLOOR', u), math_node('FLOOR', v)), 4.)
    warp = math_node('LESS_THAN', step, 2.)
    weft = math_node('SUBTRACT', 1., warp)
    across = math_node('ADD', math_node('MULTIPLY', warp, math_node('SUBTRACT', math_node('FRACT', u), .5)),
                       math_node('MULTIPLY', weft, math_node('SUBTRACT', math_node('FRACT', v), .5)))
    height = math_node('SUBTRACT', 1., math_node('MULTIPLY', math_node('MULTIPLY', across, across), 3.2))
    bump = tree.nodes.new('ShaderNodeBump')
    bump.inputs['Strength'].default_value = .5
    bump.inputs['Distance'].default_value = .004
    tree.links.new(height, bump.inputs['Height'])
    tree.links.new(bump.outputs[0], shader.inputs['Normal'])
    mix = tree.nodes.new('ShaderNodeMix')
    mix.data_type = 'RGBA'
    mix.inputs[6].default_value, mix.inputs[7].default_value = (.012, .013, .014, 1), (.05, .052, .056, 1)
    tree.links.new(warp, mix.inputs[0])
    tree.links.new(mix.outputs[2], shader.inputs['Base Color'])


def cloth_coordinates(v):
    """Arc length around the leg and height, so that the weave has the same size everywhere."""
    x0, z0 = (v[:, 0].min() + v[:, 0].max()) / 2 - 8, (v[:, 2].min() + v[:, 2].max()) / 2
    angle, radius = np.arctan2(v[:, 2] - z0, x0 - v[:, 0]), np.hypot(v[:, 0] - x0, v[:, 2] - z0)
    grid = np.linspace(-np.pi, np.pi, 181)
    median = np.array([np.median(radius[near]) if (near := np.abs(angle - g) < .06).any() else np.nan for g in grid])
    known = np.isfinite(median)
    median = np.interp(grid, grid[known], median[known])
    speed = np.hypot(median, np.gradient(median, grid))
    length = np.r_[0, np.cumsum((speed[1:] + speed[:-1]) / 2 * np.diff(grid))]
    return np.c_[np.interp(angle, grid, length), v[:, 1], np.zeros(len(v))]


# --- model -------------------------------------------------------------------------------------

def rotation_z(angle, x=0., y=0.):
    return Matrix.Translation((x, y, 0)) @ Matrix.Rotation(angle, 4, 'Z')


class Brace:
    """One copy of the brace in the scene."""

    def __init__(self, model, wanted=lambda part: True, lift=lambda part: 0., tilt_deg=0., turn_deg=0.,
                 offset=(0, 0, 0)):
        self.model, self.items = model, []
        self.base = (Matrix.Translation(offset) @ Matrix.Rotation(math.radians(turn_deg), 4, 'Y')
                     @ Matrix.Rotation(math.radians(tilt_deg), 4, 'Z'))
        for part in model['parts']:
            if wanted(part):
                self.items.append((part, lift(part), self.add(part)))

    def add(self, part):
        vertices = np.frombuffer(base64.b64decode(part['vertices']), np.float32).reshape(-1, 3)
        faces = np.frombuffer(base64.b64decode(part['faces']), np.uint32).reshape(-1, 3)
        return add_mesh(part['name'], vertices, faces, part['kind'])

    def bend(self, flexion):
        model = self.model
        angle = math.radians(flexion + model['extension_deg'])
        at = min(flexion, len(model['shank_offsets']) - 1.001)
        i, w = int(at), at - int(at)
        x, y = np.array(model['shank_offsets'][i]) * (1 - w) + np.array(model['shank_offsets'][i + 1]) * w
        links = np.unwrap(np.array(model['link_directions'][i:i + 2]), axis=0)
        shank = rotation_z(angle, x, y)
        for part, lift, item in self.items:
            matrix = Matrix.Translation((0, 0, lift))
            if part['moves_with'] != 'thigh':
                matrix = matrix @ shank
            if part['moves_with'] in 'AB':
                k = 'AB'.index(part['moves_with'])
                turn = links[0][k] * (1 - w) + links[1][k] * w
                matrix = matrix @ rotation_z(turn, *model['pivots'][part['moves_with']])
            item.matrix_world = TO_BLENDER @ self.base @ matrix
        bpy.context.view_layer.update()

    def stand_on(self, floor, flexion):
        """Bend and move down or up until the lowest point is on the floor."""
        self.bend(flexion)
        rise = (floor - lowest([item for *_, item in self.items])) / SCALE
        self.base = Matrix.Translation((0, rise, 0)) @ self.base
        self.bend(flexion)


def add_mesh(name, vertices, faces, kind):
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(vertices.tolist(), [], faces.tolist())
    mesh.materials.append(material(kind))
    if kind == 'carbon':
        attribute = mesh.attributes.new('cloth', 'FLOAT_VECTOR', 'POINT')
        attribute.data.foreach_set('vector', cloth_coordinates(np.asarray(vertices, float)).astype(np.float32).ravel())
    item = bpy.data.objects.new(name, mesh)
    bpy.context.scene.collection.objects.link(item)
    bpy.context.view_layer.objects.active = item
    item.select_set(True)
    bpy.ops.object.shade_smooth()
    bpy.ops.object.shade_auto_smooth(angle=.6)
    item.select_set(False)
    return item


def add_stl(path, kind):
    bpy.ops.wm.stl_import(filepath=str(path))
    item = bpy.context.object
    item.data.materials.clear()
    item.data.materials.append(material(kind))
    bpy.ops.object.shade_smooth()
    bpy.ops.object.shade_auto_smooth(angle=.5)
    return item


# --- studio ------------------------------------------------------------------------------------

def studio(samples, width, aspect):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.render.engine = 'CYCLES'
    preferences = bpy.context.preferences.addons['cycles'].preferences
    preferences.compute_device_type = 'METAL' if sys.platform == 'darwin' else 'NONE'
    preferences.get_devices()
    for device in preferences.devices:
        device.use = True
    scene.cycles.device = 'GPU' if sys.platform == 'darwin' else 'CPU'
    scene.cycles.samples, scene.cycles.use_denoising = samples, True
    scene.view_settings.view_transform = 'Khronos PBR Neutral'
    scene.render.resolution_x, scene.render.resolution_y = width, int(width * aspect)
    scene.world = bpy.data.worlds.new('studio')
    scene.world.use_nodes = True
    background = scene.world.node_tree.nodes['Background']
    background.inputs[0].default_value, background.inputs[1].default_value = (.86, .90, .95, 1), .55

    def softbox(location, size, power, color=(1, 1, 1)):
        light = bpy.data.lights.new('softbox', 'AREA')
        light.size, light.energy, light.color = size, power, color
        item = bpy.data.objects.new('softbox', light)
        scene.collection.objects.link(item)
        item.location = location
        item.rotation_euler = (-Vector(location)).to_track_quat('-Z', 'Y').to_euler()

    softbox((-5, -6, 7), 3.5, 620)
    softbox((7, -4, 3), 2.5, 260, (.88, .94, 1))
    softbox((2, 6, 5), 3, 420)
    return scene


def backdrop(scene, floor):
    """A floor with a round transition into a wall, so there is no horizon line."""
    profile = [(-14, 0), (9, 0)] + [(9 + 6 * math.sin(a), 6 - 6 * math.cos(a)) for a in np.linspace(.1, math.pi / 2, 16)]
    profile.append((15, 30))
    vertices = [(x, y, floor + z) for y, z in profile for x in (-40, 40)]
    faces = [(2 * i, 2 * i + 1, 2 * i + 3, 2 * i + 2) for i in range(len(profile) - 1)]
    mesh = bpy.data.meshes.new('backdrop')
    mesh.from_pydata(vertices, [], faces)
    paper = bpy.data.materials.new('paper')
    paper.use_nodes = True
    paper.node_tree.nodes['Principled BSDF'].inputs['Base Color'].default_value = (*BACKDROP, 1)
    paper.node_tree.nodes['Principled BSDF'].inputs['Roughness'].default_value = 1
    mesh.materials.append(paper)
    item = bpy.data.objects.new('backdrop', mesh)
    scene.collection.objects.link(item)
    for polygon in mesh.polygons:
        polygon.use_smooth = True


def lowest(items):
    out = 0.
    for item in items:
        if item.type == 'MESH':
            points = np.empty(len(item.data.vertices) * 3)
            item.data.vertices.foreach_get('co', points)
            matrix = np.array(item.matrix_world)
            out = min(out, (points.reshape(-1, 3) @ matrix[2, :3] + matrix[2, 3]).min())
    return out


def to_the_right(azimuth):
    """Unit vector to the right of the picture, brace axes."""
    azimuth = math.radians(azimuth)
    return Vector((math.cos(azimuth), 0, -math.sin(azimuth)))


def aim(scene, target, azimuth, elevation, distance, lens):
    """The camera looks at `target` (mm, brace axes). Azimuth 0 is the outer side, negative is the front."""
    azimuth, elevation = math.radians(azimuth), math.radians(elevation)
    direction = Vector((math.cos(elevation) * math.sin(azimuth), math.sin(elevation),
                        math.cos(elevation) * math.cos(azimuth)))
    target = Vector(target)
    camera = bpy.data.cameras.new('camera')
    camera.lens = lens
    item = bpy.data.objects.new('camera', camera)
    scene.collection.objects.link(item)
    item.location = TO_BLENDER @ (target + direction * distance)
    item.rotation_euler = (TO_BLENDER @ target - item.location).to_track_quat('-Z', 'Y').to_euler()
    scene.camera = item
    bpy.context.view_layer.update()


def render(scene, name):
    folder = BUILD / 'render'
    folder.mkdir(exist_ok=True)
    scene.render.filepath = str(folder / name)
    bpy.ops.render.render(write_still=True)


# --- shots -------------------------------------------------------------------------------------

def hero(model, samples, width):
    scene = studio(samples, width, .58)
    aside = to_the_right(-38)
    floor = -2.3
    Brace(model, tilt_deg=6, offset=aside * -165).stand_on(floor, 24)
    Brace(model, tilt_deg=-40, turn_deg=100, offset=aside * 185).stand_on(floor, 88)
    backdrop(scene, floor)
    aim(scene, (0, -8, 0), -38, 9, 2350, 100)
    render(scene, 'hero.png')


def hinge(model, samples, width):
    scene = studio(samples, width, .625)
    Brace(model).bend(55)
    backdrop(scene, lowest(scene.objects))
    aim(scene, (-14, -14, 60), -26, 12, 880, 150)
    render(scene, 'hinge.png')


# Shift of each part of the outer hinge along z in the exploded view, mm.
EXPLODED_LAYERS = {0: -56, 1: -24, 2: 0, 3: 26, 4: 58, -1: -92}
LABELS = {'Pad': 'Pad', 'Cup': 'Steel cup', 'Link A': 'Link', 'Thigh frame': 'Thigh frame', 'Shank frame': 'Shank frame',
          'Link B': 'Link', 'Cover': 'Printed cover', 'Bolt M6 T1': 'M6 bolt', 'Outer tube T2': 'Steel tube',
          'Rivet cap S2': 'Rivet'}


def exploded(model, samples, width):
    scene = studio(samples, width, .56)

    def wanted(part):
        return part['kind'] not in ('carbon', 'lining') and part['side'] in (0, 1)

    def lift(part):
        if part['name'].startswith('Bolt'):
            return 98
        if part['name'].startswith(('Outer tube', 'Inner tube')):
            return 40 if part['name'].startswith('Outer') else -40
        return EXPLODED_LAYERS[part['layer']]

    brace = Brace(model, wanted, lift)
    brace.bend(41)
    # Only the ends of the frames that belong to this hinge.
    for part, _, item in brace.items:
        if part['name'].endswith('frame'):
            bpy.ops.mesh.primitive_cube_add(size=1)
            box = bpy.context.object
            box.scale, box.location, box.hide_render = (1.6, .8, .95), (.02, -.72, -.09), True
            cut = item.modifiers.new('cut', 'BOOLEAN')
            cut.object, cut.operation, cut.solver = box, 'INTERSECT', 'EXACT'
    for item in list(scene.objects):
        if item.type == 'LIGHT':
            item.data.energy *= 1.1
    backdrop(scene, -1.6)
    aim(scene, (2, -10, 76), -52, 13, 760, 100)
    labels = []
    for part, _, item in brace.items:
        if part['name'] in LABELS:
            if part['name'].endswith('frame'):
                up = 1 if part['name'].startswith('Thigh') else -1
                centre = TO_BLENDER @ Vector((2, -9 + up * 34, 72))
            else:
                middle = sum((Vector(c) for c in item.bound_box), Vector()) / 8
                middle += Vector((-16, 15, 0)) if part['name'] == 'Pad' else Vector()       # beside the tape
                centre = item.matrix_world @ middle
            x, y, _ = world_to_camera_view(scene, scene.camera, centre)
            labels.append(dict(text=LABELS[part['name']], x=round(x, 4), y=round(1 - y, 4)))
    render(scene, 'exploded.png')
    (BUILD / 'render' / 'exploded.json').write_text(json.dumps(labels, indent=1))


def layers(model, samples, width):
    """The same brace three times: titanium and hinges, with carbon, with the lining and pads."""
    scene = studio(samples, width, .5)
    aside = to_the_right(-38)
    steps = (('carbon', 'lining', 'pad', 'tape'), ('lining', 'pad', 'tape'), ())
    for i, hidden in enumerate(steps):
        Brace(model, lambda part, hidden=hidden: part['kind'] not in hidden, tilt_deg=8,
              offset=aside * (i - 1) * 265).bend(38)
    backdrop(scene, lowest(scene.objects))
    aim(scene, (0, -4, 0), -38, 10, 2600, 100)
    render(scene, 'layers.png')


def mould(model, samples, width):
    """The mould of the thigh cuff: closed with the frame bolted on, and taken apart."""
    scene = studio(samples, width, .56)
    aside = to_the_right(-38)
    apart = dict(wedge=Vector((70, 0, -20)), side_inner=Vector((0, 0, -85)), side_outer=Vector((0, 0, 45)))
    for place, spread in ((-190, 0), (150, 1)):
        for part, shift in apart.items():
            item = add_stl(BUILD / 'work' / f'mould_thigh_{part}.stl', 'mould')
            item.matrix_world = TO_BLENDER @ Matrix.Translation(aside * place + shift * spread)
        if not spread:
            Brace(model, lambda part: part['name'] == 'Thigh frame', offset=aside * place).bend(0)
    backdrop(scene, lowest(scene.objects))
    aim(scene, (25, 95, 0), -38, 22, 2150, 100)
    render(scene, 'mould.png')


def flexion(model, samples, width):
    scene = studio(samples, width, .8)
    brace = Brace(model, tilt_deg=model['lean_deg'])
    brace.bend(135)
    backdrop(scene, -3.1)
    aim(scene, (45, -10, 0), -28, 8, 1500, 100)
    top = model['max_flexion_deg']
    for frame in range(25):                              # the way back is the same frames in reverse
        brace.bend(top * (1 - math.cos(math.pi * frame / 24)) / 2)
        render(scene, f'flexion_{frame:02d}.png')


if __name__ == '__main__':
    options = sys.argv[sys.argv.index('--') + 1:]
    shots = dict(hero=hero, hinge=hinge, exploded=exploded, layers=layers, mould=mould, flexion=flexion)
    shot = shots[options[0]]
    shot(json.loads((BUILD / 'viewer' / 'model.json').read_text()),
         int(options[1]) if len(options) > 1 else 64, int(options[2]) if len(options) > 2 else 1600)
