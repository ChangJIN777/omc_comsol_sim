---
name: project-calcgom-decisions
description: CalcGOM.m (g0 calc) synced master<-chang and |n.D|^2 D_perp fix applied 2026-12-03 on In_dev; pre-fix gMB not comparable on curved faces
metadata:
  type: project
---

On 2026-12-03 `omc-comsol-master/nanobeam/CalcGOM.m` was synced to the `omc-comsol-chang/nanobeam/CalcGOM.m` version. The user first declined, then asked for, the D_perp fix. It is now applied on branch In_dev in both trees (byte-identical, 411 lines; `oDnExpr` uses `abs(nx*emw.Dx+ny*emw.Dy+nz*emw.Dz)^2`). The derivation doc is `omc-comsol-chang/nanobeam/CalcGOM_derivation.md`.

**Why:** the old sum n_i^2|D_i|^2 form dropped cross terms on elliptical hole walls and tilted sidewalls.

**How to apply:** gMB/gOM results from before 2026-12-03 are not comparable on curved or tilted faces; flag this when the user compares old and new g0 values. Leave .m files to the orchestrator/user unless asked. Related: [[user-physicist-omc]].
