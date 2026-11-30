# Fibula Planner

Fusion add-in for planning a fibula free flap in mandible reconstruction. You pick the
mandible, the fibula and two resection planes, then choose a number of segments, and
an automatic first plan appears. As you edit the joints, roll, height, twist and
spacing, every fragment is redrawn in two places: in the leg, where it is cut from
the fibula, and at the mandible, where it goes. The same colour means the same piece.
The saw kerf is removed on the waste side of every fibula cut.

## How to use

The button is at **PSI > Implant > Fibula Flap Plan**, and also in **Solid > Create**
and **Mesh > Create**. The preview updates live, and **Create bodies** commits the plan.

1. **Case**
   - **Mandible**: the mandible as it is now, in its CT position. Mesh or solid.
   - **Fibula**: the donor fibula, in its CT position in the leg.
   - **Tibia** (optional): tells which fibula end is proximal and which face is medial.
     Without it, the plan guesses from the fibula's shape.
   - **Vessels** (optional): the peroneal artery and perforators. They are carried
     with each segment.
   - **Resection A / B**: click the mandible where the cut goes, which sets the plane
     across the bone there, or pick a construction plane or a planar face. Each plane
     has **shift** (along its normal, or drag the arrow) and two **tilts**.
   - **Show original bodies** keeps the picked bodies visible under the preview.
2. **Plan**
   - **Segments** (1-6), and **Auto plan** to reset your edits to a fresh plan.
   - **Pedicle at**: the resection end that receives the proximal end of the bone
     chain.
   - **Roll**: at 0 deg the fibula's medial face looks buccal. It rotates every
     segment about its own axis.
   - **Height**: raises the whole construct towards the alveolar crest. The effect
     tapers to zero where the bone runs vertical (ramus).
   - **Distal offset**: the distance from the distal fibula tip to the first cut.
     Keep 6-7 cm or more for the ankle.
   - **Saw kerf**, **Bone between kerfs** (the minimum waste between two adjacent
     cuts) and **Min segment** (the shortest segment the auto plan may use).
   - **Joint** group: pick a joint, then slide it along the jaw, raise it, or tilt
     its plane.
   - **Segment** group: pick a segment, then add **twist** or **extra spacing**. The
     spacing moves the segment further up the fibula, for example to skip a bad
     perforator zone.
3. **View**: draws the leg beside the jaw or in place, and shows or hides the fibula
   in the leg, the reconstruction, the vessels, the cut planes and the resected
   piece or fibula remainder.

The box at the bottom reports, for the current plan:

- each segment's length, its two cut angles and where it lies on the fibula;
- the defect length and the deviation of the construct from the mandible;
- the distal and proximal margins, and the fibula length used;
- the waste between cuts and the bone contact at each joint;
- any warnings.

Check them before you commit.

**Create bodies** does three things:

- stores the plan in the design as an attribute (`FibulaPlanner/plan`, with the
  parameters, body tokens, report and guide planes);
- writes the STL files and `plan.json` to `work/export_<time>` beside the installed
  add-in;
- adds the pieces as mesh bodies in a new component **Fibula plan &lt;date&gt;**.

Reopening the dialog on the same design reloads the stored plan.

## External Python

The geometry runs in a separate Python process (`fp_engine.py`), because Fusion's own
Python has no numpy. It needs Python 3.10 or newer, 64-bit, with:

```powershell
py -3.10 -m pip install numpy scipy trimesh manifold3d shapely
```

The add-in looks for that Python in this order:

1. the `FIBULAPLANNER_PYTHON` environment variable;
2. a `python_path.txt` beside the installed add-in, naming the interpreter;
3. the usual install folders (`%LOCALAPPDATA%\Programs\Python\Python310` to `313`);
4. `py -3.10`.

## Install

Run `install.ps1` in PowerShell. It copies the add-in into Fusion's AddIns folder.
Then restart Fusion, or start it from *Utilities > Add-Ins*. It is also installed by
[fusion-psi-suite](https://github.com/iagoandreu/fusion-psi-suite)'s `install_all.ps1`.

## Files

| File | What it is |
|---|---|
| `FibulaPlanner.py` | Shell: registers the command and hot-reloads the core. |
| `fib_core.py` | Dialog, preview graphics, plan storage, commit. |
| `fp_engine.py` | The planning geometry (numpy, trimesh, manifold3d), run as a resident process. |
| `psi_tab.py` | Shared PSI toolbar tab (same file in every add-in of the suite). |
| `tools/fp.py` | Dev-bridge client (only active with a `devbridge.on` file). |

## Before you use a result clinically

This is a planning aid. It is not validated medical device software, and it comes with
no warranty (MIT licence). Check every plan in Fusion yourself, and validate the tool
for its intended use within your quality system before you rely on it (ISO 13485:2016,
4.1.6). Never commit patient data to this repository.

## Licence

MIT - see [LICENSE](LICENSE).
