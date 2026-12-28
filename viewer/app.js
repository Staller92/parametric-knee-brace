// Viewer of one built design: build/<design>/viewer/model.json, written by kneebrace/assembly.py.
// Brace frame: x points back, y up, z across the leg. The thigh stands still, the shank moves.
'use strict';

const $ = id => document.getElementById(id);
const view = $('view');
// A link can open a certain state: ?design=kh-s17&flexion=90&view=hinge&explode=10&leg=1
const query = new URLSearchParams(location.search);
const design = query.get('design') || 'kh-s17';
const folder = `../build/${design}/viewer/`;
const RAD = Math.PI / 180;
const EARS_LAYER = 2;                       // layers are moved apart from the ears
const SMOOTH = new Set(['carbon', 'lining', 'pad']);

const VIEWS = {                             // azimuth, elevation, distance
  quarter: [-0.75, 0.35], outer: [0, 0.02], inner: [Math.PI, 0.02], front: [-Math.PI / 2, 0.05],
  back: [Math.PI / 2, 0.05], top: [0, 1.45], hinge: [-0.35, 0.18, 430],
};

// --- data ---------------------------------------------------------------------------------------

function decode(text, Type) {
  const raw = atob(text), bytes = new Uint8Array(raw.length);
  for (let i = 0; i < raw.length; i++) bytes[i] = raw.charCodeAt(i);
  return new Type(bytes.buffer);
}

function geometry(vertices, faces) {
  const g = new THREE.BufferGeometry();
  g.setAttribute('position', new THREE.BufferAttribute(vertices, 3));
  g.setIndex(new THREE.BufferAttribute(faces, 1));
  g.computeVertexNormals();
  return g;
}

/** Normals that are smooth on curved faces and sharp on edges over about 32 degrees. */
function creased(source) {
  const g = source.toNonIndexed(), p = g.attributes.position.array, count = p.length / 9;
  const face = new Float32Array(count * 3), normal = new Float32Array(p.length);
  const corner = new Int32Array(count * 3), index = new Map(), faces = [];
  for (let i = 0; i < count; i++) {
    const o = i * 9;
    const ax = p[o + 3] - p[o], ay = p[o + 4] - p[o + 1], az = p[o + 5] - p[o + 2];
    const bx = p[o + 6] - p[o], by = p[o + 7] - p[o + 1], bz = p[o + 8] - p[o + 2];
    face[i * 3] = ay * bz - az * by; face[i * 3 + 1] = az * bx - ax * bz; face[i * 3 + 2] = ax * by - ay * bx;
    for (let j = 0; j < 3; j++) {
      const q = o + j * 3, key = [0, 1, 2].map(k => Math.round(p[q + k] * 200)).join();
      if (!index.has(key)) { index.set(key, faces.length); faces.push([]); }
      corner[i * 3 + j] = index.get(key);
      faces[corner[i * 3 + j]].push(i);
    }
  }
  for (let i = 0; i < count; i++) {
    const [x, y, z] = face.subarray(i * 3, i * 3 + 3), length = Math.hypot(x, y, z) || 1;
    for (let j = 0; j < 3; j++) {
      let sx = 0, sy = 0, sz = 0;
      for (const f of faces[corner[i * 3 + j]]) {
        const u = face[f * 3], v = face[f * 3 + 1], w = face[f * 3 + 2], m = Math.hypot(u, v, w);
        if (m && (u * x + v * y + w * z) / m / length > 0.85) { sx += u; sy += v; sz += w; }
      }
      const m = Math.hypot(sx, sy, sz) || 1;
      normal.set([sx / m, sy / m, sz / m], (i * 3 + j) * 3);
    }
  }
  g.setAttribute('normal', new THREE.BufferAttribute(normal, 3));
  return g;
}

function turnAndShift(angle, x, y, z = 0) {
  const c = Math.cos(angle), s = Math.sin(angle);
  return new THREE.Matrix4().set(c, -s, 0, x, s, c, 0, y, 0, 0, 1, z, 0, 0, 0, 1);
}

// --- scene --------------------------------------------------------------------------------------

function start(model, gaps) {
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true, preserveDrawingBuffer: true });
  renderer.setPixelRatio(Math.min(devicePixelRatio, 2));
  renderer.localClippingEnabled = true;
  view.prepend(renderer.domElement);
  const scene = new THREE.Scene(), camera = new THREE.PerspectiveCamera(30, 1, 5, 8000);
  scene.add(new THREE.HemisphereLight(0xffffff, 0x8a8a88, 1.4));
  for (const [position, power] of [[[300, 500, 400], 1.5], [[-400, 200, -300], 0.9]]) {
    const light = new THREE.DirectionalLight(0xffffff, power);
    light.position.set(...position);
    scene.add(light);
  }
  const plane = new THREE.Plane(new THREE.Vector3(0, 0, -1), 1e4);

  const brace = new THREE.Group(), thigh = new THREE.Group(), shank = new THREE.Group();
  shank.matrixAutoUpdate = false;
  brace.rotation.z = model.lean_deg * RAD;       // the leg stands upright when it is straight
  brace.add(thigh, shank);
  scene.add(brace);

  const material = (color, metal) => new THREE.MeshStandardMaterial({
    color, roughness: metal ? 0.38 : 0.7, metalness: metal ? 0.4 : 0, side: THREE.DoubleSide, clippingPlanes: [plane],
  });
  const meshes = [], links = [];
  for (const part of model.parts) {
    const g = geometry(decode(part.vertices, Float32Array), decode(part.faces, Uint32Array));
    const color = new THREE.Color(...part.color.map(v => (v / 255) ** 2.2));
    const metal = ['titanium', 'steel', 'fastener'].includes(part.kind);
    const mesh = new THREE.Mesh(SMOOTH.has(part.kind) ? g : creased(g), material(color, metal));
    const side = { '-1': ', inner side', 0: '', 1: ', outer side' }[part.side];
    mesh.userData = { ...part, vertices: null, faces: null, label: part.name + side };
    if (part.moves_with === 'A' || part.moves_with === 'B') { mesh.matrixAutoUpdate = false; links.push(mesh); }
    (part.moves_with === 'thigh' ? thigh : shank).add(mesh);
    meshes.push(mesh);
  }

  const leg = {
    thigh: decode(model.leg.thigh, Float32Array), shank: decode(model.leg.shank, Float32Array),
    share: decode(model.leg.share, Float32Array),
  };
  leg.mesh = new THREE.Mesh(geometry(leg.thigh.slice(), decode(model.leg.faces, Uint32Array)), material(0xc99a80));
  leg.mesh.userData = { label: 'Leg (scan)', kind: 'leg' };
  leg.mesh.visible = false;
  brace.add(leg.mesh);
  meshes.push(leg.mesh);

  const state = { flexion: 0, explode: 0, azimuth: -0.75, elevation: 0.35, distance: 1000, target: new THREE.Vector3(), playing: 0 };

  function draw() {
    const { azimuth, elevation, distance, target } = state;
    camera.position.set(target.x + distance * Math.cos(elevation) * Math.sin(azimuth),
      target.y + distance * Math.sin(elevation), target.z + distance * Math.cos(elevation) * Math.cos(azimuth));
    camera.lookAt(target);
    renderer.render(scene, camera);
  }

  /** The thigh part of the skin stands, the shank part follows the brace, the knee is a blend. */
  function bendLeg() {
    if (!leg.mesh.visible) return;
    const position = leg.mesh.geometry.attributes.position, p = position.array, m = shank.matrix.elements;
    for (let i = 0, j = 0; i < leg.share.length; i++, j += 3) {
      const w = leg.share[i], x = leg.shank[j], y = leg.shank[j + 1];
      p[j] = w * leg.thigh[j] + (1 - w) * (m[0] * x + m[4] * y + m[12]);
      p[j + 1] = w * leg.thigh[j + 1] + (1 - w) * (m[1] * x + m[5] * y + m[13]);
      p[j + 2] = w * leg.thigh[j + 2] + (1 - w) * leg.shank[j + 2];
    }
    position.needsUpdate = true;
    leg.mesh.geometry.computeVertexNormals();
    leg.mesh.geometry.boundingSphere = null;
  }

  function bend(flexion) {
    state.flexion = Math.max(0, Math.min(model.max_flexion_deg, flexion));
    const last = model.shank_offsets.length - 2, i = Math.min(last, Math.floor(state.flexion)), w = state.flexion - i;
    const between = (a, b) => a + w * (b - a);
    const offset = [0, 1].map(k => between(model.shank_offsets[i][k], model.shank_offsets[i + 1][k]));
    shank.matrix.copy(turnAndShift((state.flexion + model.extension_deg) * RAD, ...offset));
    for (const mesh of links) {
      const k = mesh.userData.moves_with === 'A' ? 0 : 1, from = model.link_directions[i][k];
      let turn = model.link_directions[i + 1][k] - from;
      turn -= 2 * Math.PI * Math.round(turn / 2 / Math.PI);
      const apart = mesh.userData.side * (mesh.userData.layer - EARS_LAYER) * state.explode;
      mesh.matrix.copy(turnAndShift(from + w * turn, ...model.pivots[mesh.userData.moves_with], apart));
    }
    bendLeg();
    $('angle').textContent = `${state.flexion.toFixed(0)}°`;
    $('flexion').value = state.flexion;
    const gap = gaps.gap_mm[Math.min(gaps.gap_mm.length - 1, Math.round(state.flexion / gaps.step_deg))];
    $('gap').textContent = `Gap between the cuffs: ${gap} mm`;
    draw();
  }

  function explode(amount) {
    state.explode = amount;
    for (const mesh of thigh.children) {
      const { layer, side } = mesh.userData;
      if (side && layer !== null) mesh.position.z = side * (layer - EARS_LAYER) * amount;
      else if (side) mesh.visible = amount < 0.3;        // through bolts and tubes would hide the layers
    }
    bend(state.flexion);
  }

  function show() {
    const wanted = { carbon: $('carbon').checked, lining: $('lining').checked, cover: $('covers').checked, leg: $('leg').checked };
    for (const mesh of meshes) {
      const { kind } = mesh.userData;
      if (kind in wanted) mesh.visible = wanted[kind];
      if (kind === 'carbon' || kind === 'lining') {
        const glass = $('glass').checked;
        Object.assign(mesh.material, { transparent: glass, opacity: glass ? 0.3 : 1, depthWrite: !glass, needsUpdate: true });
      }
    }
    bend(state.flexion);
  }

  function look(name) {
    [state.azimuth, state.elevation, state.distance = 1000] = VIEWS[name];
    state.target.set(0, name === 'hinge' ? -10 : -5, 0);
    draw();
  }

  function resize() {
    const { clientWidth: width, clientHeight: height } = view;
    renderer.setSize(width, height, false);
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
    draw();
  }

  // --- controls ---------------------------------------------------------------------------------

  let timer = 0;
  function play(on) {
    state.playing = on ? 1 : 0;
    $('play').textContent = on ? 'Pause' : 'Play';
    $('play').setAttribute('aria-pressed', on);
    cancelAnimationFrame(timer);
    let before = performance.now();
    const step = now => {
      const next = state.flexion + state.playing * (now - before) * 0.045;
      before = now;
      if (next >= model.max_flexion_deg) state.playing = -1;
      if (next <= 0) state.playing = 1;
      bend(next);
      timer = requestAnimationFrame(step);
    };
    if (on) timer = requestAnimationFrame(step);
  }

  $('name').textContent = model.name;
  $('flexion').max = model.max_flexion_deg;
  $('flexion').oninput = e => { play(false); bend(+e.target.value); };
  $('play').onclick = () => play(!state.playing);
  $('explode').oninput = e => explode(+e.target.value);
  $('section').oninput = e => { plane.constant = e.target.value > 109 ? 1e4 : +e.target.value; draw(); };
  for (const id of ['carbon', 'lining', 'covers', 'leg', 'glass']) $(id).onchange = show;
  for (const button of document.querySelectorAll('[data-view]')) button.onclick = () => look(button.dataset.view);

  const ray = new THREE.Raycaster(), pointers = new Map();
  let pinch = 0;
  const spread = () => { const [a, b] = [...pointers.values()]; return Math.hypot(a[0] - b[0], a[1] - b[1]); };
  const canvas = renderer.domElement;
  const zoom = factor => { state.distance = Math.max(120, Math.min(3000, state.distance * factor)); draw(); };

  function nameUnder(event) {
    const box = view.getBoundingClientRect();
    const at = new THREE.Vector2((event.clientX - box.left) / box.width * 2 - 1, 1 - (event.clientY - box.top) / box.height * 2);
    ray.setFromCamera(at, camera);
    const hit = ray.intersectObjects(meshes).find(h => h.object.visible && plane.distanceToPoint(h.point) >= 0);
    $('part').textContent = hit ? hit.object.userData.label : '';
  }

  canvas.addEventListener('pointerdown', e => {
    canvas.setPointerCapture(e.pointerId);
    pointers.set(e.pointerId, [e.clientX, e.clientY]);
    if (pointers.size === 2) pinch = spread();
  });
  for (const type of ['pointerup', 'pointercancel']) canvas.addEventListener(type, e => pointers.delete(e.pointerId));
  canvas.addEventListener('pointermove', e => {
    const old = pointers.get(e.pointerId);
    if (!old) { if (!state.playing) nameUnder(e); return; }
    const dx = e.clientX - old[0], dy = e.clientY - old[1];
    pointers.set(e.pointerId, [e.clientX, e.clientY]);
    if (pointers.size === 2) { const now = spread(); zoom(pinch / now); pinch = now; return; }
    if (e.shiftKey || e.buttons === 2) {
      const scale = state.distance * 0.0006;
      state.target.addScaledVector(new THREE.Vector3().setFromMatrixColumn(camera.matrix, 0), -dx * scale)
        .addScaledVector(new THREE.Vector3().setFromMatrixColumn(camera.matrix, 1), dy * scale);
    } else {
      state.azimuth -= dx * 0.008;
      state.elevation = Math.max(-1.5, Math.min(1.5, state.elevation + dy * 0.008));
    }
    draw();
  });
  canvas.addEventListener('contextmenu', e => e.preventDefault());
  canvas.addEventListener('wheel', e => { e.preventDefault(); zoom(Math.exp(e.deltaY * 0.001)); }, { passive: false });
  addEventListener('resize', resize);

  resize();
  look(query.get('view') in VIEWS ? query.get('view') : 'quarter');
  $('leg').checked = query.get('leg') === '1';
  $('explode').value = Number(query.get('explode')) || 0;
  bend(query.has('flexion') ? Number(query.get('flexion')) || 0 : 30);
  show();
  explode(Number($('explode').value));
}

async function load(name) {
  const response = await fetch(folder + name);
  if (!response.ok) throw new Error(`${name}: ${response.status}`);
  return response.json();
}

Promise.all([load('model.json'), load('cuff_gap.json')]).then(([model, gaps]) => start(model, gaps)).catch(error => {
  console.error(error);
  $('message').hidden = false;
  $('message').textContent = 'No model was found. Run "python -m kneebrace build" and reload the page.';
});
