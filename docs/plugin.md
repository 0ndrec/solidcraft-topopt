# The TopOpt plugin for SolidCraft — user guide

The TopOpt plugin (v0.13.0, SolidCraft 0.55 or later; tested with 0.58) does **topology optimization** in your model. You say where material may go, where the part is held and where it is pushed; the plugin finds the stiffest shape from the share of material you allow and inserts it into the model as a body.

![The TopOpt panel and ribbon in SolidCraft, with the FPV frame study (examples/fpv-frame)](images/solidcraft-panel.png)

## Install

1. Build the package `build/topopt.zip` ([development.md](development.md)).
2. Install it from **Preferences › Plugins** in SolidCraft. The app lists the permissions the plugin asks for:
   - model commands (read bodies and faces, `view.pick` rays, body meshes, insert and convert meshes);
   - the `file` command group and a **`results`** folder with read and write access: meshes go there, and TopOpt Solver exchanges jobs through it. Choose a folder, e.g. `<repo>/build/results`;
   - the clock;
   - limits: fuel up to 10 T, 1024 MiB of memory.
3. **Restart SolidCraft.** The app caches the plugin's buttons; until a restart the ribbon may show old ones.

From the command line (as the project's scripts do), installing takes two steps: a `dry_run` returns the `approval`, then the install uses it:

```sh
solidcraft-cli --keep-plugin-approvals exec plugin.install '{"path": "<repo>/build/topopt.zip", "dry_run": true}'

solidcraft-cli --keep-plugin-approvals exec plugin.install '{"path": "<repo>/build/topopt.zip", "approval": "<from dry_run>", "replace": true, "approve": {"command_groups": ["file"], "fuel": 10000000000000, "memory_mib": 1024, "folders": [{"name": "results", "path": "<repo>/build/results", "read": true, "write": true}]}}'
```

After installing, the **Plugins** group of the **Model** tab has 10 buttons with icons; **TopOpt panel** opens the panel (docked right; move it left or down if you like).

## Workflow

The **Next** row at the top of the panel always tells you the next step.

### 1. Design body — **Design body…**

Pick the body material may occupy (a blank, or the part's envelope). The dialog:

| Field | Meaning |
|---|---|
| Design body | The domain body |
| Keep empty | Bodies whose space must stay free: bolt heads, cables, neighbouring parts |
| Material | A preset, or Custom (then set E, ν and density on the Material tab) |
| Keep | How much of the body's volume the result may use, % (default 30) |
| Element size | Element edge, mm; 0 = from the budget |
| Element budget | More elements give finer detail and take longer (40 000: a few minutes without the solver) |
| Thinnest member | Smallest strut or wall, mm; 0 = about three elements |

### 2. Supports — **Add support…**

Pick the faces of the design body that are bolted, clamped or resting on something. Untick **Hold in X/Y/Z** to let a face slide along that axis. Add as many supports as you need.

Every support ends up joined to the part (Settings: **Join every support to the part**, on by default). Left to itself, the optimizer leads the load into the nearest supports and may leave a far bolt hole without any material. When that happens, the study runs again with each such support made to hold the load alone in a helper load case, which takes longer; the warnings say so.

### 3. Loads — **Add load…**

Pick the faces the force acts on; it is spread evenly over them.
- **Along X, Y, Z**: the total force Fx, Fy, Fz in N (default 1000 N down, −Z).
- **Pushing into the faces**: the force's magnitude, N, into the faces.
- **Load case**: loads with the same number act together; different numbers are separate situations the part must survive.

### Optional: faces that must not change — **Keep surface…**

Pick faces that have to stay exactly as they are: mating, sealing, sliding or visible faces, which neither the optimization nor the mesh may touch. For each kept surface:
- a solid layer under the faces is taken out of the optimization. It is **Solid depth** mm deep, or the pad thickness (about 1.5 elements) with 0. Like the pads under supports and loads, it counts towards the volume target;
- the result's surface there is **the CAD model's own triangles** of those faces (the body's tessellation from SolidCraft), stitched watertight to the rest of the part. The optimization, smoothing, fillets and mesh simplification do not touch them, and nothing grows out of the body.

A kept surface holds nothing and carries no force: it only keeps the shape. To also hold the face, add a support on it.

Accuracy: a kept face is the body's tessellation itself, up to its edges and corners: a hole stays a round hole however coarse the elements are. On an L-bracket with 1 mm elements and every face but four kept (Ø3 and Ø20 holes among them), no point of the kept faces was off the CAD faces. Version 0.9.0, which pinned the optimization's own mesh to them, had 26 % of them off, the worst by 0.24 mm, with ragged hole rims. Curved faces are as smooth as the tessellation: 0.05 mm chord error, coarser on a body too detailed for one `model.mesh` call.

How it works: the plugin reads the body's tessellation and asks SolidCraft which face each triangle lies on (one `view.pick` ray per triangle). After the mesh is made, its triangles on the kept faces are cut out and the original triangles go in. Where the mesh already meets a kept face's edge, the two are welded vertex to vertex; elsewhere the gap between them is filled with a strip of triangles in the neighbouring face. If a group of kept faces cannot be stitched (the check finds an open edge, a crossing or a fold), that group stays as the optimization made it, pinned to the faces, and the result's warnings say so.

The table on the **Setup** tab lists the supports, loads and kept surfaces. **Double-click** a row to open its dialog and change or delete it. **Delete…** removes an item by number; **Clear all** removes them all.

### 4. Run — **Optimize**

Optimize is a long-running job: progress and Cancel are in the operations panel (bottom right).
- If **TopOpt Solver** is running (below), the plugin voxelizes the body in 1–2 s and hands the job over; the solver uses every core. Press **Refresh** on the **Run** tab to see its progress.
- Without the solver, the job runs inside SolidCraft on one thread, 3–5 times slower.

### 5. Result — **Create body**

Inserts the result as a mesh body and, when "Create body makes a solid" is on (Mesh tab), converts it to a solid. The conversion repairs the mesh first (SolidCraft's Convert Mesh with Repair: holes, doubled, flipped and stray facets). Since SolidCraft 0.58 a command that fails ends the plugin's whole run, so when the conversion is refused nothing is inserted and the message says why: Re-mesh with the HC smoother and try again, or untick "Create body makes a solid" to insert the mesh body. The **Run** tab shows the result first: mass, the deflection and stress check (below), volume share and compliance (lower is stiffer); then the run (outcome, iterations and time), grid, triangles, genus (through-holes) and warnings, and the study's status. It also shows how the result holds up: the result, made solid where it has material, is analysed once more under every load case, giving its **largest deflection** in mm and the **von Mises stress** in MPa (99 % of the material is below the first number; the second is the highest single voxel). Compare the stress with your material's strength divided by a safety factor; for a 3D print, use the strength across layers.

![The Run tab after the FPV frame study: mass, deflection and stress, per load case too](images/fpv-panel-run.png)

**Re-mesh** makes a new mesh from the saved densities with other Mesh settings (triangles, smoothing, smoother, finer surface, sharp edges, threshold) without optimizing again. Trimming happens during Optimize (Re-mesh keeps what was trimmed). If a run's mesh cannot be made, the optimization is not lost: the densities are kept, a warning says why, and Re-mesh with other settings (fewer smoothing passes, another smoother) makes the mesh.

The surface is made from the optimizer's smooth (filtered) densities, sampled twice as finely: members come out round instead of beaded. With the default settings this takes some seconds more than before; set "Finer surface" to 1 for the fastest mesh.

**Round the joints** (Mesh, on by default): where struts meet the solid layers under supports and loads, fillets of 1.5 elements (or the radius set on the Advanced tab) are added, like a rounded boolean union in an implicit CAD system. Larger radii round more visibly but may close small openings next to the joints.

**Trim dead weight** (Advanced, off by default): after Optimize, thin spikes and hooks are removed one by one as long as the part loses no more than the given percentage of its stiffness. Such pieces mostly carry some load, so expect it to remove little; the Run tab shows what was trimmed.

With "Keep the body's faces exact" and "Keep its sharp edges sharp" (both on by default), the result's mounting faces lie on the design body's faces and its edges and corners on the body's edges and corners. If the sharp edges cannot be kept without the surface crossing itself, they are rounded and the Run tab says so in its warnings.

## Panel tabs

Each tab starts with a short note on what it is for, and each setting's label gives its unit, what more or less of it does and, where it helps, its default. The dialogs' fields explain how to choose them, and each command's ribbon button and menu row says in its tooltip what it does (SolidCraft 0.57+).

| Tab | Content |
|---|---|
| **Setup** | Design body, Add support, Add load, Keep surface; the item table; Delete, Clear all |
| **Run** | Optimize, Create body, Re-mesh, Refresh; study status (where it runs, time estimate); the result |
| **Settings** | Keep %, element size, element budget, thinnest member, join every support to the part (on), max iterations (default 150), time limit (480 s) |
| **Material** | Preset (aluminium 6061 and 7075, structural steel, stainless 316, Ti-6Al-4V, PLA, PETG, ABS, PA12, Custom); E, ν, density |
| **Mesh** | Triangles (up to 50 000), smoothing passes (20), smoother, a list (Bilateral, the default: keeps creases and gives the most accurate surface; HC, which keeps the volume; Taubin, the fastest), finer surface (2 = round members, 1 = faster), keep the body's faces exact, keep its sharp edges sharp, round the joints to supports and loads, remove floating pieces, fill closed cavities, Create body makes a solid |
| **Advanced** | Use TopOpt Solver when it is running; pad thickness under supports and loads; SIMP penalty; final sharpness β; move limit; surface density threshold; keep the volume while smoothing; fillet radius (0 = 1.5 elements); trim dead weight costing up to a given % of stiffness (0 = off) |

Every change in the panel is one undo step. The study is stored in the design file, and the densities in the plugin's data inside the design (for Re-mesh).

## TopOpt Solver: all CPU cores

The SolidCraft sandbox gives a plugin one thread (about 17 % of a 6-core CPU). TopOpt Solver is a separate program that solves the same jobs on every core.

1. Double-click `build/solver/start-topopt-solver.cmd` (built by `scripts/build-solver.sh`). A "TopOpt Solver" window opens; minimize it.
2. It watches `build/results`, or the folder you pass as its first argument. That folder must be the plugin's `results` folder.
3. The Run tab's **Runs on** row then says "TopOpt Solver, N threads", and Optimize hands its jobs over.
4. Closing the window stops the solver. Pressing Optimize again cancels the solver's previous job.

To keep the solver running but unused, untick "Use TopOpt Solver when it is running" on the **Advanced** tab.

**With an NVIDIA GPU**, start `build/solver/start-topopt-cuda-solver.cmd` instead (only one of the two on a folder). TopOpt CUDA Solver takes the same jobs and solves the finite-element systems on the GPU, about twice as fast on the examples, with the same result. The result's **Solved on** row names the GPU, or says CPU when the GPU could not be used (the warnings say why). See [topopt-cuda.md](topopt-cuda.md).

The solver also solves studies without SolidCraft, from the command line and scripts: [topopt-solver.md](topopt-solver.md).

## Tips

- Start with a budget of 20–40 thousand elements and Keep 25–35 %; run the final study finer.
- What each setting costs and gives, measured on one bracket: [settings-guide.md](settings-guide.md).
- Give the thinnest part of the body at least 8 elements (otherwise you get a warning and a slow run).
- Put supports and loads on **faces of the design body**, not of neighbouring parts.
- A solid layer always stays under supports and loads (its thickness is on the Advanced tab): these are the mounting surfaces.
- A spongy result: raise Thinnest member or the iterations. Thin struts breaking: use smaller elements.

## Limitations

- The body must be in the root component: mesh and pick coordinates are taken as world coordinates.
- On a coarse grid the result's volume is 2–8 % below the target: keeping the faces exact trims voxelization half-cells.
- Curved edges of the design body (a hole's rim) follow its tessellation from `model.mesh`, so they are slightly polygonal.
- The result mesh has at most 50 000 triangles, because the host lets a plugin write at most 1 MiB at a time.
- The first run after installing uses the baseline compiler and is about twice as slow; the compiled code is then cached.
- The solver's progress in the panel updates on Refresh, not by itself, and the panel has no Cancel for a solver job.
- SolidCraft's Convert Mesh can rebuild a mesh's faces as planes and cylinders (Reconstruct), but on optimized parts it refused every result tried (FPV frame, bracket), after minutes, so Create body leaves the faces as triangles.
- The plugin cannot read its sandbox budget yet: in SolidCraft 0.58 to 0.60.1 the host's `craft:host/limits` query is linked only for plugins without panels. A study too big for the sandbox stops with the host's message; start TopOpt Solver for those.

## Troubleshooting

| You see | Do |
|---|---|
| Old or broken ribbon buttons | Restart SolidCraft after installing |
| "item N: its faces were not found on the body" | The face is too small for the grid: lower Element size |
| Optimize stops running out of fuel | The study is too big for the sandbox: start TopOpt Solver or lower the budget |
| "Runs on: SolidCraft, 1 core (TopOpt Solver not running)" while the solver runs | Different folders: the solver's folder and the plugin's `results` folder must be the same |
| An empty or broken result | Check that supports and loads are on the same body and Keep is not too small |
| Create body stops with "mesh.convert failed" | SolidCraft could not make the mesh a solid, so nothing was inserted. Re-mesh with the HC smoother or 40 smoothing passes and Create body again (see [settings-guide.md](settings-guide.md)), or untick "Create body makes a solid" (Mesh tab) to insert the mesh body |
| "N of M supports had no material at first; optimized again…" | Normal: the optimizer led the load into the nearest supports only, so the study ran again with each of the others made to hold the load, and every support is joined. It takes longer. |
| "the support at (x, y, z) mm is not joined to the part" | The time limit ended the run first (raise it), the support holds fewer than three directions, or "Join every support to the part" (Settings) is off |
