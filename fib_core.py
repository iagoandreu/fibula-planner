"""Fibula Planner - the working module behind FibulaPlanner.py (hot-reloaded).

Fibula free flap for mandible reconstruction, planned live:
    pick the mandible, fibula (and tibia, vessels), two resection planes,
    choose the number of segments -> an automatic first plan, then edit joints,
    roll, height, twist and spacing while every fragment is redrawn in two
    places at once: in the leg (where it is cut from the CT fibula) and at the
    mandible (where it goes). Same colour = same piece. The saw kerf is cut on
    the waste side of every fibula osteotomy.

The geometry runs in fp_engine.py (py -3.10, numpy/trimesh/manifold3d) as a
resident process; this module only talks to Fusion. Lengths: Fusion cm inside,
mm everywhere else.
"""

import adsk.core
import adsk.fusion

import array
import hashlib
import json
import math
import os
import subprocess
import sys
import time
import traceback
import types

ADDIN_DIR = os.path.dirname(os.path.realpath(__file__))
ENGINE = os.path.join(ADDIN_DIR, 'fp_engine.py')
WORK = os.path.join(ADDIN_DIR, 'work')
LOG_PATH = os.path.join(ADDIN_DIR, 'FibulaPlanner.log')
VERSION = '0.1.0'
ATTR = 'FibulaPlanner'
CM = 10.0
MM = 0.1
NO_WINDOW = 0x08000000 if os.name == 'nt' else 0
# Fusion's embedded Python sets PYTHONHOME/PYTHONPATH; an external interpreter
# inheriting them dies at startup (macOS), so launch it without them.
EXT_ENV = {k: v for k, v in os.environ.items()
           if not (k.startswith('PYTHON') or k == '__PYVENV_LAUNCHER__')}

CMD_PLAN = 'FibulaPlanner_Plan'
CMD_NAMES = {CMD_PLAN: 'Fibula Flap Plan'}
PANELS = ['SolidCreatePanel', 'ParaMeshCreatePanel']

DEFAULTS = {'n_seg': 3, 'pedicle': 'A', 'roll': 0.0, 'height': 0.0, 'distal_offset': 70.0,
            'kerf': 0.4, 'bridge': 0.5, 'min_len': 20.0, 'margin_distal': 70.0,
            'margin_proximal': 50.0, 'max_angle': 45.0}
PLANE_RGB = {'mandible': (255, 255, 255), 'leg': (230, 30, 30)}


def log(msg):
    try:
        with open(LOG_PATH, 'a', encoding='utf-8') as fh:
            fh.write('%s  %s\n' % (time.strftime('%H:%M:%S'), msg))
    except Exception:
        pass


def short_error(tb):
    for line in reversed(tb.strip().splitlines()):
        line = line.strip()
        if line and not line.startswith(('File "', 'Traceback', '^', '~')):
            return line
    return tb.strip().splitlines()[-1]


def state():
    st = sys.modules.get('_fp_state')
    if st is None:
        st = types.ModuleType('_fp_state')
        st.command = None
        st.server = None
        st.python = None
        st.meshes = {}
        st.groups = {}        # mesh key -> CustomGraphicsGroup
        st.hidden = []        # bodies whose light bulb we switched off
        st.params = None
        st.result = None
        st.bases = {}         # manipulator drag bases
        st.busy = False
        sys.modules['_fp_state'] = st
    return st


# --------------------------------------------------------------------------- #
# engine process
# --------------------------------------------------------------------------- #

def find_python():
    cands = []
    if os.environ.get('FIBULAPLANNER_PYTHON'):
        cands.append([os.environ['FIBULAPLANNER_PYTHON']])
    txt = os.path.join(ADDIN_DIR, 'python_path.txt')
    if os.path.exists(txt):
        with open(txt, encoding='utf-8') as fh:
            line = fh.read().strip()
        if line:
            cands.append([line])
    local = os.environ.get('LOCALAPPDATA', '')
    for v in ('310', '311', '312', '313'):
        cands.append([os.path.join(local, 'Programs', 'Python', 'Python%s' % v, 'python.exe')])
    cands.append(['py', '-3.10'])
    for c in cands:
        try:
            r = subprocess.run(c + ['-c', 'import numpy, scipy, trimesh, manifold3d, shapely'],
                               capture_output=True, timeout=90, creationflags=NO_WINDOW, env=EXT_ENV)
            if r.returncode == 0:
                return c
        except Exception:
            continue
    return None


def python_cmd():
    st = state()
    if not st.python:
        st.python = find_python() or []
    if not st.python:
        raise RuntimeError('No Python with numpy, scipy, trimesh, manifold3d and shapely was '
                           'found. Set FIBULAPLANNER_PYTHON or write its path in python_path.txt.')
    return list(st.python)


class Server:
    def __init__(self):
        self.proc = subprocess.Popen(python_cmd() + [ENGINE, '--serve'],
                                     stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, creationflags=NO_WINDOW, env=EXT_ENV,
                                     text=True, bufsize=1)
        self.case_key = None
        self.mtime = os.path.getmtime(ENGINE)

    def alive(self):
        return self.proc.poll() is None

    def ask(self, req):
        self.proc.stdin.write(json.dumps(req) + '\n')
        self.proc.stdin.flush()
        line = self.proc.stdout.readline()
        if not line:
            raise RuntimeError('the Fibula Planner engine stopped')
        out = json.loads(line)
        if not out.get('ok'):
            raise RuntimeError(out.get('error', 'engine error'))
        return out

    def close(self):
        try:
            self.proc.kill()
        except Exception:
            pass


def engine():
    st = state()
    srv = st.server
    if srv is None or not srv.alive() or srv.mtime != os.path.getmtime(ENGINE):
        if srv is not None:
            srv.close()
        srv = st.server = Server()
        st.groups_valid = False
    return srv


def shutdown():
    st = state()
    if st.server is not None:
        st.server.close()
        st.server = None


def body_key(b):
    try:
        return b.entityToken
    except Exception:
        return '%s|%s' % (b.name, id(b))


def body_triangles(body):
    mb = adsk.fusion.MeshBody.cast(body)
    if mb:
        pm = mb.mesh
        if pm and pm.triangleCount > 0 and pm.quadCount == 0 and pm.polygonCount == 0:
            return pm.nodeCoordinatesAsDouble, pm.triangleNodeIndices
        dm = mb.displayMesh
        return dm.nodeCoordinatesAsDouble, dm.nodeIndices
    bb = body.boundingBox
    diag = bb.minPoint.distanceTo(bb.maxPoint) or 1.0
    calc = adsk.fusion.BRepBody.cast(body).meshManager.createMeshCalculator()
    calc.surfaceTolerance = max(diag / 6000.0, 1.0e-4)
    calc.maxSideLength = diag / 40.0
    calc.maxAspectRatio = 10.0
    calc.maxNormalDeviation = math.radians(8.0)
    tm = calc.calculate()
    return tm.nodeCoordinatesAsDouble, tm.nodeIndices


def write_mesh(body):
    """World-space triangles in mm, as raw arrays the engine reads."""
    st = state()
    key = body_key(body)
    hit = st.meshes.get(key)
    if hit and all(os.path.exists(p) for p in hit.values()):
        return hit
    c, t = body_triangles(body)
    occ = getattr(body, 'assemblyContext', None)
    if occ is not None:
        m = occ.transform2
        c2 = []
        for i in range(0, len(c), 3):
            p = adsk.core.Point3D.create(c[i], c[i + 1], c[i + 2])
            p.transformBy(m)
            c2.extend((p.x, p.y, p.z))
        c = c2
    os.makedirs(WORK, exist_ok=True)
    tag = 'm%s' % hashlib.md5(key.encode('utf-8')).hexdigest()[:12]
    paths = {'coords': os.path.join(WORK, tag + '_v.bin'),
             'tris': os.path.join(WORK, tag + '_f.bin')}
    with open(paths['coords'], 'wb') as fh:
        array.array('d', [v * CM for v in c]).tofile(fh)
    with open(paths['tris'], 'wb') as fh:
        array.array('i', t).tofile(fh)
    st.meshes[key] = paths
    return paths


def load_case(bodies):
    """bodies: dict mandible/fibula/tibia/vessels -> Fusion bodies. Loads once per set."""
    srv = engine()
    key = '|'.join(body_key(b) for b in [bodies['mandible'], bodies['fibula']] +
                   ([bodies['tibia']] if bodies.get('tibia') else []) + list(bodies.get('vessels', [])))
    if srv.case_key != key:
        req = {'mandible': write_mesh(bodies['mandible']), 'fibula': write_mesh(bodies['fibula']),
               'vessels': [write_mesh(v) for v in bodies.get('vessels', [])]}
        if bodies.get('tibia'):
            req['tibia'] = write_mesh(bodies['tibia'])
        srv.info = srv.ask({'cmd': 'load', 'meshes': req})['info']
        srv.case_key = key
        drop_groups()
    return srv


# --------------------------------------------------------------------------- #
# graphics
# --------------------------------------------------------------------------- #

def _root(app):
    return adsk.fusion.Design.cast(app.activeProduct).rootComponent


def drop_groups(app=None):
    app = app or adsk.core.Application.get()
    st = state()
    st.groups = {}
    try:
        groups = _root(app).customGraphicsGroups
        for i in range(groups.count - 1, -1, -1):
            g = groups.item(i)
            try:
                if g.id.startswith(ATTR):
                    g.deleteMe()
            except Exception:
                pass
    except Exception:
        pass


def _color(rgb, opacity=1.0):
    c = adsk.core.Color.create(int(rgb[0] * 255), int(rgb[1] * 255), int(rgb[2] * 255), 255)
    return adsk.fusion.CustomGraphicsBasicMaterialColorEffect.create(
        c, adsk.core.Color.create(int(rgb[0] * 90), int(rgb[1] * 90), int(rgb[2] * 90), 255),
        adsk.core.Color.create(40, 40, 40, 255), adsk.core.Color.create(0, 0, 0, 255),
        8.0, float(opacity))


def _coords(flat_mm):
    return adsk.fusion.CustomGraphicsCoordinates.create([v * MM for v in flat_mm])


def visible_groups(cmd):
    inp = cmd.commandInputs
    show = {'leg': _bool(inp, 'show_leg'), 'mandible': _bool(inp, 'show_mand')}
    return show, _bool(inp, 'show_ves'), _bool(inp, 'show_planes'), _bool(inp, 'show_ghost')


def draw(app, res, cmd):
    """Meshes are cached by content key; only new ones are built."""
    st = state()
    root = _root(app)
    show, ves, planes, ghost = visible_groups(cmd) if cmd else (
        {'leg': True, 'mandible': True}, True, True, True)
    keep = set()
    for m in res['meshes']:
        k = m['key']
        keep.add(k)
        g = st.groups.get(k)
        if g is None:
            if 'v' not in m:
                continue      # the engine thought we had it; drawn next time
            g = root.customGraphicsGroups.add()
            g.id = '%s|%s' % (ATTR, k)
            ent = g.addMesh(_coords(m['v']), m['f'], m['n'], [])
            ent.color = _color(m['color'], m['opacity'])
            ent.isSelectable = False
            st.groups[k] = g
        vis = show.get(m['group'], True)
        if 'Vessels' in m['name'] and not ves:
            vis = False
        if m['opacity'] < 1 and m['name'] in ('Resected', 'Fibula remainder') and not ghost:
            vis = False
        g.isVisible = vis
    for k in list(st.groups):
        if k not in keep:
            try:
                st.groups.pop(k).deleteMe()
            except Exception:
                pass
    # planes, polylines, joint markers: one throwaway group
    for i in range(root.customGraphicsGroups.count - 1, -1, -1):
        g = root.customGraphicsGroups.item(i)
        try:
            if g.id == ATTR + '|overlay':
                g.deleteMe()
        except Exception:
            pass
    g = root.customGraphicsGroups.add()
    g.id = ATTR + '|overlay'
    if planes:
        for pl in res['planes']:
            if not show.get(pl['group'], True):
                continue
            c = pl['corners']
            flat = [x for q in c for x in q]
            rgb = pl.get('color') or ((1.0, 1.0, 1.0) if pl['group'] == 'mandible' else (0.9, 0.1, 0.1))
            ent = g.addMesh(_coords(flat), [0, 1, 2, 0, 2, 3, 0, 2, 1, 0, 3, 2], [], [])
            ent.color = _color(rgb, 0.35)
            ent.isSelectable = False
            ln = g.addLines(_coords(flat), [0, 1, 1, 2, 2, 3, 3, 0], False)
            ln.color = adsk.fusion.CustomGraphicsSolidColorEffect.create(
                adsk.core.Color.create(int(rgb[0] * 255), int(rgb[1] * 255), int(rgb[2] * 255), 255))
            ln.weight = 2.0
    for pl in res['polylines']:
        if not show.get(pl['group'], True):
            continue
        pts = pl['pts']
        flat = [x for q in pts for x in q]
        ln = g.addLines(_coords(flat), list(range(len(pts))), True)
        ln.color = adsk.fusion.CustomGraphicsSolidColorEffect.create(adsk.core.Color.create(20, 20, 20, 255))
        ln.weight = 1.5
        ln.isSelectable = False
    try:
        app.activeViewport.refresh()
    except Exception:
        pass


# --------------------------------------------------------------------------- #
# dialog
# --------------------------------------------------------------------------- #

def _bool(inputs, iid):
    it = inputs.itemById(iid)
    return bool(it.value) if it else True


def _sel(inputs, iid):
    it = inputs.itemById(iid)
    return [it.selection(i).entity for i in range(it.selectionCount)] if it else []


def _cmd_id(cmd):
    try:
        return cmd.parentCommandDefinition.id
    except Exception:
        return '?'


def _dist(group, iid, name, mm, tip):
    d = group.addDistanceValueCommandInput(iid, name, adsk.core.ValueInput.createByReal(mm * MM))
    d.tooltip = tip
    d.isVisible = True
    return d


def _float(group, iid, name, lo, hi, step, val, tip):
    f = group.addFloatSpinnerCommandInput(iid, name, '', lo, hi, step, val)
    f.tooltip = tip
    return f


def on_created(app, cmd):
    st = state()
    st.command = cmd
    st.result = None
    st.bases = {}
    st.bodies = {}
    prev = stored_plan(app)
    p = dict(DEFAULTS)
    if prev:
        p.update(prev.get('params', {}))
    st.params = p
    cmd.setDialogInitialSize(400, 720)
    cmd.okButtonText = 'Create bodies'
    inp = cmd.commandInputs

    t1 = inp.addTabCommandInput('tab_case', 'Case').children
    for iid, name, tip, lim in (
            ('mand', 'Mandible', 'The mandible as it is now (CT position)', (1, 1)),
            ('fib', 'Fibula', 'The donor fibula, in its CT position in the leg', (1, 1)),
            ('tib', 'Tibia', 'Optional: tells which end is proximal and which face is medial', (0, 1)),
            ('ves', 'Vessels', 'Optional: peroneal artery / perforators, carried with each segment', (0, 0))):
        s = t1.addSelectionInput(iid, name, tip)
        s.addSelectionFilter('MeshBodies')
        s.addSelectionFilter('SolidBodies')
        s.setSelectionLimits(*lim)
    for side in ('A', 'B'):
        s = t1.addSelectionInput('res' + side, 'Resection ' + side,
                                 'Click the mandible where the cut goes (the plane is set across '
                                 'the bone there), or pick a construction plane / planar face')
        s.addSelectionFilter('MeshBodies')
        s.addSelectionFilter('SolidBodies')
        s.addSelectionFilter('ConstructionPlanes')
        s.addSelectionFilter('PlanarFaces')
        s.setSelectionLimits(0, 1)
        r = p.get('res' + side) or {}
        _dist(t1, 'shift' + side, '  shift', r.get('shift', 0.0),
              'Move the resection plane along its normal (drag the arrow)')
        _float(t1, 'tiltu' + side, '  tilt 1 (deg)', -60, 60, 1, r.get('tilt_u', 0.0), 'Tilt about the first in-plane axis')
        _float(t1, 'tiltv' + side, '  tilt 2 (deg)', -60, 60, 1, r.get('tilt_v', 0.0), 'Tilt about the second in-plane axis')
    t1.addBoolValueInput('show_source', 'Show original bodies', True, '', False)

    t2 = inp.addTabCommandInput('tab_plan', 'Plan').children
    t2.addIntegerSpinnerCommandInput('n_seg', 'Segments', 1, 6, 1, int(p['n_seg']))
    t2.addBoolValueInput('auto', 'Auto plan (reset edits)', False, '', False)
    dd = t2.addDropDownCommandInput('pedicle', 'Pedicle at', adsk.core.DropDownStyles.TextListDropDownStyle)
    dd.listItems.add('Resection A end', p['pedicle'] == 'A')
    dd.listItems.add('Resection B end', p['pedicle'] == 'B')
    _float(t2, 'roll', 'Roll (deg)', -180, 180, 5, p['roll'],
           '0 = the fibula medial face looks buccal. Rotates every segment about its own axis')
    _dist(t2, 'height', 'Height', p['height'], 'Raise the whole construct towards the alveolar crest')
    _dist(t2, 'distal_offset', 'Distal offset', p['distal_offset'],
          'Distance from the distal fibula tip to the first cut (keep >= 6-7 cm for the ankle)')
    _float(t2, 'kerf', 'Saw kerf (mm)', 0.0, 3.0, 0.05, p['kerf'], 'Blade thickness: removed on the waste side')
    _float(t2, 'bridge', 'Bone between kerfs (mm)', 0.0, 20.0, 0.5, p['bridge'],
           'Minimum waste left between two adjacent fibula cuts')
    _float(t2, 'min_len', 'Min segment (mm)', 10.0, 60.0, 1.0, p['min_len'], 'Shortest segment the auto plan may use')

    g = t2.addGroupCommandInput('g_joint', 'Joint')
    gj = g.children
    gj.addDropDownCommandInput('joint', 'Joint', adsk.core.DropDownStyles.TextListDropDownStyle)
    _dist(gj, 'jshift', 'Slide along jaw', 0.0, 'Move this osteotomy along the mandible (drag the arrow)')
    _dist(gj, 'jheight', 'Height', 0.0, 'Raise / lower this joint only')
    _float(gj, 'jtiltu', 'Tilt 1 (deg)', -45, 45, 1, 0.0, 'Tilt this osteotomy plane')
    _float(gj, 'jtiltv', 'Tilt 2 (deg)', -45, 45, 1, 0.0, 'Tilt this osteotomy plane')
    g = t2.addGroupCommandInput('g_seg', 'Segment')
    gs = g.children
    gs.addDropDownCommandInput('seg', 'Segment', adsk.core.DropDownStyles.TextListDropDownStyle)
    _float(gs, 'twist', 'Twist (deg)', -180, 180, 5, 0.0, 'Extra roll of this segment only')
    _float(gs, 'gap', 'Extra spacing (mm)', -10, 80, 1, 0.0,
           'Move this segment further up the fibula (skip a bad perforator zone)')

    t3 = inp.addTabCommandInput('tab_view', 'View').children
    t3.addBoolValueInput('leg_beside', 'Leg drawn beside the jaw', True, '', bool(p.get('leg_beside', True)))
    for iid, name in (('show_leg', 'Fibula in the leg'), ('show_mand', 'Reconstruction'),
                      ('show_ves', 'Vessels'), ('show_planes', 'Cut planes'),
                      ('show_ghost', 'Resected piece / fibula remainder')):
        t3.addBoolValueInput(iid, name, True, '', True)

    info = inp.addTextBoxCommandInput('info', '', 'Pick mandible, fibula and the two resections.', 14, True)
    info.isFullWidth = True

    if prev:
        for iid, tok in prev.get('bodies', {}).items():
            it = inp.itemById(iid)
            for t in (tok if isinstance(tok, list) else [tok]):
                ents = adsk.fusion.Design.cast(app.activeProduct).findEntityByToken(t)
                if it and ents:
                    try:
                        it.addSelection(ents[0])
                    except Exception:
                        pass
        # the stored planes are the truth; Fusion pre-fills a selection input with
        # whatever was selected in the canvas, which would re-pick the plane
        for side in ('A', 'B'):
            inp.itemById('res' + side).clearSelection()
    _sync_lists(cmd)


def _sync_lists(cmd):
    st = state()
    inp = cmd.commandInputs
    n = int(st.params['n_seg'])
    for iid, count, fmt in (('joint', n - 1, 'Joint %d  (S%d | S%d)'), ('seg', n, 'Segment %d')):
        dd = inp.itemById(iid)
        if dd.listItems.count == count:
            continue
        sel = dd.selectedItem.index if dd.selectedItem else 0
        dd.listItems.clear()
        for k in range(count):
            dd.listItems.add(fmt % ((k + 1, k + 1, k + 2) if iid == 'joint' else (k + 1,)),
                             k == min(sel, count - 1))
    inp.itemById('g_joint').isVisible = n > 1


def _idx(inp, iid):
    dd = inp.itemById(iid)
    return dd.selectedItem.index if dd and dd.selectedItem else 0


def _plane_from(entity, sel_point):
    """A resection plane from whatever was picked. Returns {'origin','normal'} mm or None."""
    cp = adsk.fusion.ConstructionPlane.cast(entity)
    face = adsk.fusion.BRepFace.cast(entity)
    if cp or face:
        pl = (cp.geometry if cp else face.geometry)
        o = face.pointOnFace if face else pl.origin
        n = pl.normal
        return {'origin': [o.x * CM, o.y * CM, o.z * CM], 'normal': [n.x, n.y, n.z]}
    if sel_point is None:
        return None
    return engine().ask({'cmd': 'pick', 'point': [sel_point.x * CM, sel_point.y * CM,
                                                  sel_point.z * CM]})['plane']


def _picked_plane(inp, side):
    it = inp.itemById('res' + side)
    if not it or it.selectionCount == 0:
        return None
    s = it.selection(0)
    pt = None
    try:
        pt = s.point
    except Exception:
        pass
    return _plane_from(s.entity, pt)


def bodies_from(inp):
    """Picked bodies, remembered: clearing a selection (to drop its blue highlight)
    must not forget the case."""
    st = state()
    b = dict(getattr(st, 'bodies', None) or {})
    for iid, key, many in (('mand', 'mandible', False), ('fib', 'fibula', False),
                           ('tib', 'tibia', False), ('ves', 'vessels', True)):
        s = _sel(inp, iid)
        if s:
            b[key] = s if many else s[0]
    st.bodies = b
    if not b.get('mandible') or not b.get('fibula'):
        return None
    b.setdefault('tibia', None)
    b.setdefault('vessels', [])
    return b


def _set_hidden(app, bodies, hide):
    st = state()
    if hide:
        for b in [bodies['mandible'], bodies['fibula'], bodies.get('tibia')] + list(bodies.get('vessels') or []):
            if b is None:
                continue
            if b.isLightBulbOn:
                b.isLightBulbOn = False
                st.hidden.append(b)
    else:
        for b in st.hidden:
            try:
                b.isLightBulbOn = True
            except Exception:
                pass
        st.hidden = []


def read_params(cmd, iid=None):
    """Dialog -> st.params. Joint and segment editors write into the per-joint lists."""
    st = state()
    p = st.params
    inp = cmd.commandInputs
    n_old = int(p['n_seg'])
    p['n_seg'] = int(inp.itemById('n_seg').value)
    p['pedicle'] = 'A' if _idx(inp, 'pedicle') == 0 else 'B'
    for k in ('roll', 'kerf', 'bridge', 'min_len'):
        p[k] = float(inp.itemById(k).value)
    for k in ('height', 'distal_offset'):
        p[k] = float(inp.itemById(k).value) * CM
    p['margin_distal'] = p['distal_offset']
    p['leg_beside'] = _bool(inp, 'leg_beside')
    for side in ('A', 'B'):
        base = p.get('res' + side) or {}
        if iid == 'res' + side or 'origin' not in base:
            pl = _picked_plane(inp, side)
            if pl:
                base = dict(base, **pl)
        if 'origin' in base:
            base['shift'] = float(inp.itemById('shift' + side).value) * CM
            base['tilt_u'] = float(inp.itemById('tiltu' + side).value)
            base['tilt_v'] = float(inp.itemById('tiltv' + side).value)
            p['res' + side] = base
    n = p['n_seg']
    if n != n_old or iid == 'auto':
        for k in ('joints', 'joint_height', 'joint_tilt', 'twist', 'extra_gap'):
            p.pop(k, None)
        _sync_lists(cmd)
        _load_editors(cmd)
        return p
    if iid in ('jshift', 'jheight', 'jtiltu', 'jtiltv') and p.get('joints'):
        j = _idx(inp, 'joint')
        b = st.bases
        if iid == 'jshift':
            p['joints'][j] = b.get('joint', p['joints'][j]) + inp.itemById('jshift').value * CM
        elif iid == 'jheight':
            jh = p.get('joint_height') or [0.0] * (n + 1)
            jh[j + 1] = inp.itemById('jheight').value * CM
            p['joint_height'] = jh
        else:
            jt = p.get('joint_tilt') or [[0.0, 0.0] for _ in range(n - 1)]
            jt[j] = [float(inp.itemById('jtiltu').value), float(inp.itemById('jtiltv').value)]
            p['joint_tilt'] = jt
    if iid in ('twist', 'gap'):
        k = _idx(inp, 'seg')
        tw = p.get('twist') or [0.0] * n
        eg = p.get('extra_gap') or [0.0] * n
        tw[k] = float(inp.itemById('twist').value)
        eg[k] = float(inp.itemById('gap').value)
        p['twist'], p['extra_gap'] = tw, eg
    return p


def _load_editors(cmd):
    """Selected joint / segment -> editor values; drag bases reset."""
    st = state()
    p, inp = st.params, cmd.commandInputs
    n = int(p['n_seg'])
    j, k = _idx(inp, 'joint'), _idx(inp, 'seg')
    st.bases = {}
    if p.get('joints') and j < len(p['joints']):
        st.bases['joint'] = p['joints'][j]
    inp.itemById('jshift').value = 0.0
    jh = p.get('joint_height') or [0.0] * (n + 1)
    inp.itemById('jheight').value = (jh[j + 1] if j + 1 < len(jh) else 0.0) * MM
    jt = p.get('joint_tilt') or [[0.0, 0.0]] * max(n - 1, 1)
    jt_j = jt[j] if j < len(jt) else [0.0, 0.0]
    inp.itemById('jtiltu').value = float(jt_j[0])
    inp.itemById('jtiltv').value = float(jt_j[1])
    tw = p.get('twist') or [0.0] * n
    eg = p.get('extra_gap') or [0.0] * n
    inp.itemById('twist').value = float(tw[k] if k < len(tw) else 0.0)
    inp.itemById('gap').value = float(eg[k] if k < len(eg) else 0.0)


def _manipulators(cmd, res):
    """Arrows in the viewport: resection shifts along the plane normal, the selected
    joint along the jaw and upwards. Origins are the drag bases, so the arrow length
    is the value."""
    st = state()
    inp = cmd.commandInputs
    pts = res.get('joint_points') or []

    def P(q):
        return adsk.core.Point3D.create(q[0] * MM, q[1] * MM, q[2] * MM)

    def V(q):
        return adsk.core.Vector3D.create(q[0], q[1], q[2])
    planes = [pl for pl in res['planes'] if pl['group'] == 'mandible']
    for side, pl in (('A', planes[0] if planes else None), ('B', planes[-1] if planes else None)):
        r = st.params.get('res' + side)
        if pl and r:
            o = [pl['origin'][i] - pl['normal'][i] * r.get('shift', 0.0) for i in range(3)]
            inp.itemById('shift' + side).setManipulator(P(o), V(pl['normal']))
    j = _idx(inp, 'joint')
    if len(pts) > 2 and j + 1 < len(pts) - 1:
        q = pts[j + 1]
        a, b = pts[j], pts[j + 2]
        t = [b[i] - a[i] for i in range(3)]
        n = math.sqrt(sum(x * x for x in t)) or 1.0
        t = [x / n for x in t]
        base = st.bases.get('joint')
        cur = st.params['joints'][j] if st.params.get('joints') else None
        off = (cur - base) if (base is not None and cur is not None) else 0.0
        o = [q[i] - t[i] * off for i in range(3)]
        inp.itemById('jshift').setManipulator(P(o), V(t))
        sup = (srv_info() or {}).get('mandible_superior', [0, 0, 1])
        inp.itemById('jheight').setManipulator(P(q), V(sup))
    tip = res.get('fibula_tip')
    if tip:
        inp.itemById('distal_offset').setManipulator(P(tip['point']), V(tip['axis']))
    inp.itemById('height').setManipulator(P(pts[len(pts) // 2]) if pts else P([0, 0, 0]),
                                          V((srv_info() or {}).get('mandible_superior', [0, 0, 1])))


def srv_info():
    st = state()
    return getattr(st.server, 'info', None) if st.server else None


def report_text(res):
    r = res['report']
    L = []
    w = r.get('warnings') or []
    for s in r['segments']:
        a = s['osteotomy_angles_deg']
        L.append('S%d  %.1f mm   cuts %.0f / %.0f deg   fibula %.0f-%.0f' % (
            s['id'], s['length_axis'], a[0], a[1], s['fibula_s_range'][0], s['fibula_s_range'][1]))
    L.append('Defect %.0f mm   deviation %.1f mm' % (r['defect_length'], r['deviation']))
    if r.get('deviation_by_n'):
        L.append('Deviation by N: ' + '  '.join('%s:%.1f' % (k, v) for k, v in r['deviation_by_n'].items()))
    L.append('Margins: distal %.0f  proximal %.0f mm   used %.0f mm' % (
        r['margin_distal'], r['margin_proximal'], r['fibula_used']))
    gaps = r.get('fibula_gaps_min') or []
    if gaps:
        L.append('Waste between cuts: ' + ', '.join('%.1f' % g for g in gaps) + ' mm')
    jc = r.get('joint_contact') or []
    if jc:
        L.append('Bone contact: ' + ', '.join('-' if c is None else '%d%%' % round(100 * c) for c in jc))
    L.append('Distal -> proximal: ' + ' '.join('S%d' % k for k in r['order_distal_to_proximal']))
    for x in w:
        L.append('WARNING: ' + x)
    L.append('(%d ms)' % r['ms'])
    return '\n'.join(L)


def replan(app, cmd, iid=None, fast=True):
    st = state()
    inp = cmd.commandInputs
    bodies = bodies_from(inp)
    if not bodies:
        inp.itemById('info').text = 'Pick the mandible and the fibula.'
        return None
    srv = load_case(bodies)
    p = read_params(cmd, iid)
    if 'origin' not in (p.get('resA') or {}) or 'origin' not in (p.get('resB') or {}):
        inp.itemById('info').text = ('Resection A and B: click the mandible where each cut goes, '
                                     'or pick a plane.')
        return None
    q = dict(p, fast=fast)
    res = srv.ask({'cmd': 'plan', 'params': q, 'have': list(st.groups)})
    used = res['params_used']
    if not p.get('joints'):
        p['joints'] = list(used['joints'])
        st.bases.setdefault('joint', p['joints'][_idx(inp, 'joint')] if p['joints'] else None)
    st.result = res
    show_src = _bool(inp, 'show_source')
    _set_hidden(app, bodies, False)
    if not show_src:
        _set_hidden(app, bodies, True)
    # the selection highlight paints over custom graphics
    draw(app, res, cmd)
    _manipulators(cmd, res)
    inp.itemById('info').text = report_text(res)
    return res


def on_input_changed(app, cmd, iid):
    st = state()
    if st.busy or iid == 'info':
        return
    st.busy = True
    try:
        if iid in ('joint', 'seg'):
            _load_editors(cmd)
            if st.result:
                _manipulators(cmd, st.result)
            return
        if iid in ('show_leg', 'show_mand', 'show_ves', 'show_planes', 'show_ghost') and st.result:
            draw(app, st.result, cmd)
            return
        replan(app, cmd, iid, fast=iid not in ('auto', 'n_seg', 'resA', 'resB', 'mand', 'fib'))
    except Exception:
        log(traceback.format_exc())
        try:
            cmd.commandInputs.itemById('info').text = 'Error: ' + short_error(traceback.format_exc())
        except Exception:
            pass
    finally:
        st.busy = False


def on_validate(cmd):
    return state().result is not None


def stored_plan(app):
    try:
        des = adsk.fusion.Design.cast(app.activeProduct)
        a = des.attributes.itemByName(ATTR, 'plan')
        return json.loads(a.value) if a else None
    except Exception:
        return None


def on_execute(app, ui, cmd):
    st = state()
    inp = cmd.commandInputs
    bodies = bodies_from(inp)
    res = replan(app, cmd, None, fast=False)
    if res is None:
        return
    commit(app, bodies, res, st.params)


def commit(app, bodies, res, p):
    """Plan attribute, STL export, mesh bodies. Must run inside the execute event or
    outside any command: Fusion rolls back edits made while a command is merely open."""
    des = adsk.fusion.Design.cast(app.activeProduct)
    toks = {'mand': body_key(bodies['mandible']), 'fib': body_key(bodies['fibula']),
            'ves': [body_key(v) for v in bodies['vessels']]}
    if bodies.get('tibia'):
        toks['tib'] = body_key(bodies['tibia'])
    plan_json = json.dumps({'params': p, 'bodies': toks, 'version': VERSION,
                            'report': res['report'], 'guide_planes': res['guide_planes']})
    des.attributes.add(ATTR, 'plan', plan_json)
    out = os.path.join(WORK, 'export_%d' % int(time.time()))
    exp = engine().ask({'cmd': 'export', 'params': p, 'dir': out})
    with open(os.path.join(out, 'plan.json'), 'w', encoding='utf-8') as fh:
        fh.write(plan_json)
    commit_bodies(app, exp['files'])
    _set_hidden(app, bodies, False)
    for b in (bodies['mandible'], bodies['fibula']):
        b.isLightBulbOn = False


def commit_bodies(app, files):
    des = adsk.fusion.Design.cast(app.activeProduct)
    root = des.rootComponent
    occ = root.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    comp = occ.component
    comp.name = 'Fibula plan %s' % time.strftime('%Y-%m-%d %H%M')
    parametric = des.designType == adsk.fusion.DesignTypes.ParametricDesignType
    base = comp.features.baseFeatures.add() if parametric else None
    if base:
        base.startEdit()
    made = []
    try:
        for f in files:
            col = comp.meshBodies.add(f['path'], adsk.fusion.MeshUnits.MillimeterMeshUnit, base) \
                if base else comp.meshBodies.add(f['path'], adsk.fusion.MeshUnits.MillimeterMeshUnit)
            mb = col.item(0)
            mb.name = f['name']
            made.append((mb, f))
    finally:
        if base:
            base.finishEdit()
    for mb, f in made:
        try:
            mb.appearance = _appearance(des, f['color'])
        except Exception:
            log('appearance: ' + traceback.format_exc())
        if 'Resected' in f['name']:
            mb.isLightBulbOn = False
    return comp


def _appearance(des, rgb):
    name = 'FP %02x%02x%02x' % tuple(int(c * 255) for c in rgb)
    a = des.appearances.itemByName(name)
    if a:
        return a
    lib = adsk.core.Application.get().materialLibraries.itemByName('Fusion Appearance Library')
    src = lib.appearances.itemByName('Plastic - Matte (White)') if lib else None
    if src is None:
        return None
    a = des.appearances.addByCopy(src, name)
    for i in range(a.appearanceProperties.count):
        pr = a.appearanceProperties.item(i)
        cp = adsk.core.ColorProperty.cast(pr)
        if cp and cp.id in ('opaque_albedo', 'generic_diffuse'):
            cp.value = adsk.core.Color.create(int(rgb[0] * 255), int(rgb[1] * 255), int(rgb[2] * 255), 255)
    return a


def on_destroy(app, cmd):
    st = state()
    drop_groups(app)
    _set_hidden(app, None, False)
    st.command = None
    st.result = None
    try:
        app.activeViewport.refresh()
    except Exception:
        pass


# --------------------------------------------------------------------------- #
# install
# --------------------------------------------------------------------------- #

_TOOLTIP = ('Fibula free flap for mandible reconstruction, planned live.\n\n'
            'Pick the mandible, the fibula (tibia and vessels optional) and the two '
            'resections; choose the number of segments for an automatic first plan, then '
            'slide joints, roll, raise and space the segments. Every piece is drawn twice, '
            'same colour: in the leg where it is cut and at the jaw where it goes. The saw '
            'kerf is taken from the waste side.')


def _install_native(app, ui, created_handler_factory):
    placed = []
    for cmd_id, name in CMD_NAMES.items():
        old = ui.commandDefinitions.itemById(cmd_id)
        if old:
            old.deleteMe()
        res = os.path.join(ADDIN_DIR, 'resources', 'plan')
        cd = ui.commandDefinitions.addButtonDefinition(cmd_id, name, _TOOLTIP,
                                                       res if os.path.isdir(res) else '')
        cd.commandCreated.add(created_handler_factory())
        for pid in PANELS:
            panel = ui.allToolbarPanels.itemById(pid)
            if panel and not panel.controls.itemById(cmd_id):
                panel.controls.addCommand(cd)
                placed.append('%s -> %s' % (name, pid))
    return '; '.join(placed)


def _uninstall_native(ui):
    for cmd_id in CMD_NAMES:
        for pid in PANELS:
            panel = ui.allToolbarPanels.itemById(pid)
            c = panel.controls.itemById(cmd_id) if panel else None
            if c:
                c.deleteMe()
        cd = ui.commandDefinitions.itemById(cmd_id)
        if cd:
            cd.deleteMe()


# --------------------------------------------------------------------------- #
# dev bridge
# --------------------------------------------------------------------------- #

def _design(app):
    return adsk.fusion.Design.cast(app.activeProduct)


def _all_bodies(app):
    out = []
    for comp in _design(app).allComponents:
        out.extend(comp.bRepBodies.item(i) for i in range(comp.bRepBodies.count))
        out.extend(comp.meshBodies.item(i) for i in range(comp.meshBodies.count))
    return out


def _body(app, name):
    for b in _all_bodies(app):
        if b.name == name:
            return b
    raise ValueError('no body %r' % name)


def dev_ping(app, job):
    return {'doc': app.activeDocument.name if app.activeDocument else None, 'version': VERSION,
            'bodies': [b.name for b in _all_bodies(app)] if app.activeDocument else []}


def dev_new_case_doc(app, job):
    """A new document with the case STLs as mesh bodies (mm, CT coordinates)."""
    doc = app.documents.add(adsk.core.DocumentTypes.FusionDesignDocumentType)
    des = _design(app)
    root = des.rootComponent
    base = root.features.baseFeatures.add()
    base.startEdit()
    names = []
    try:
        for name, path in job['stls'].items():
            mb = root.meshBodies.add(path, adsk.fusion.MeshUnits.MillimeterMeshUnit, base).item(0)
            mb.name = name
            names.append(name)
    finally:
        base.finishEdit()
    for name, rgb in job.get('colors', {}).items():
        try:
            _body(app, name).appearance = _appearance(des, rgb)
        except Exception:
            pass
    return {'doc': doc.name, 'bodies': names}


def dev_open(app, job):
    app.userInterface.commandDefinitions.itemById(CMD_PLAN).execute()
    return {'opened': True}


def dev_set(app, job):
    """Drive the open dialog: selections by body name, picks by mm point, values."""
    st = state()
    cmd = st.command
    if cmd is None:
        raise RuntimeError('dialog not open')
    inp = cmd.commandInputs
    t0 = time.time()
    for iid, names in job.get('select', {}).items():
        it = inp.itemById(iid)
        it.clearSelection()
        for n in (names if isinstance(names, list) else [names]):
            it.addSelection(_body(app, n))
    # resection planes given directly (dev only: a mouse pick gives a Selection.point)
    for side in ('A', 'B'):
        pl = job.get('plane' + side)
        if pl:
            st.params['res' + side] = dict(st.params.get('res' + side) or {}, **pl)
    for iid, v in job.get('values', {}).items():
        it = inp.itemById(iid)
        if isinstance(it, adsk.core.DropDownCommandInput):
            it.listItems.item(int(v)).isSelected = True
        elif isinstance(it, adsk.core.DistanceValueCommandInput):
            it.value = float(v) * MM
        else:
            it.value = v
    for iid in job.get('changed', ['n_seg']):
        on_input_changed(app, cmd, iid)
    for it in ('mand', 'fib', 'tib', 'ves', 'resA', 'resB'):
        try:
            inp.itemById(it).clearSelection() if job.get('clear_highlight') else None
        except Exception:
            pass
    res = st.result
    return {'secs': round(time.time() - t0, 2), 'info': inp.itemById('info').text,
            'params': st.params, 'groups': len(st.groups)}


def dev_pick(app, job):
    """Resection by a point on the mandible, as a click would give it."""
    st = state()
    pl = engine().ask({'cmd': 'pick', 'point': job['point']})['plane']
    st.params['res' + job['side']] = dict(st.params.get('res' + job['side']) or {}, **pl)
    on_input_changed(app, st.command, 'shift' + job['side'])
    return {'plane': pl, 'info': st.command.commandInputs.itemById('info').text}


def dev_shot(app, job):
    vp = app.activeViewport
    cam = vp.camera
    if job.get('eye'):
        e, t, u = job['eye'], job['target'], job.get('up', [0, 0, 1])
        cam.eye = adsk.core.Point3D.create(*[x * MM for x in e])
        cam.target = adsk.core.Point3D.create(*[x * MM for x in t])
        cam.upVector = adsk.core.Vector3D.create(*u)
    elif job.get('view'):
        cam.viewOrientation = getattr(adsk.core.ViewOrientations, job['view'] + 'ViewOrientation')
    if job.get('extent'):
        cam.setExtents(job['extent'] * MM, job['extent'] * MM)
    cam.isSmoothTransition = False
    vp.camera = cam
    if job.get('fit', True):
        vp.fit()
    adsk.doEvents()
    vp.refresh()
    ok = vp.saveAsImageFile(job['path'], job.get('w', 1600), job.get('h', 1000))
    return {'ok': ok, 'path': job['path']}


def dev_close(app, job):
    app.userInterface.terminateActiveCommand()
    return {'closed': True}


def dev_ok(app, job):
    st = state()
    # as the OK button: plan, close, commit. Command.doExecute(True) closed the dialog
    # without firing our execute handler, and edits made while the command is still
    # open are rolled back when it closes.
    bodies = bodies_from(st.command.commandInputs)
    res = replan(app, st.command, None, fast=False)
    p = json.loads(json.dumps(st.params))
    app.userInterface.terminateActiveCommand()
    if res is None:
        return {'done': False}
    commit(app, bodies, res, p)
    return {'done': True}


def dev_close_doc(app, job):
    doc = app.activeDocument
    if not doc.name.startswith('Untitled'):
        return {'refused': doc.name}
    doc.close(False)
    return {'closed': True}


def dev_exec(app, job):
    out = {}
    exec(job['code'], {'adsk': adsk, 'app': app, 'out': out, 'state': state, 'core': sys.modules[__name__]})
    return out


DEV_COMMANDS = {'ping': dev_ping, 'new_case_doc': dev_new_case_doc, 'open': dev_open,
                'set': dev_set, 'pick': dev_pick, 'shot': dev_shot, 'close': dev_close,
                'ok': dev_ok, 'close_doc': dev_close_doc, 'exec': dev_exec}

# --- PSI toolbar tab (psi_tab.py, shared by the suite) ----------------------------------- #

PSI_ENTRIES = [(CMD_PLAN, 'implant')]


def install(*args):
    res = _install_native(*args)
    import psi_tab
    psi_tab.adopt(args[1], PSI_ENTRIES)
    return res


def uninstall(ui):
    import psi_tab
    for cid, _g in PSI_ENTRIES:
        psi_tab.unplace(ui, cid)
    _uninstall_native(ui)
