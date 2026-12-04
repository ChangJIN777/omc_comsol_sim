---
name: comsol-license-fnl
description: Windows workstation COMSOL 6.3 uses a shared Harvard FNL (27005@license.seas.harvard.edu); only 2 seats each of STRUCTURALMECHANICS/MEMS/ACOUSTICS, often all held by other cluster users
metadata:
  type: reference
---

COMSOL 6.3.0.420 on the Windows workstation is the only install (C:\Program Files\COMSOL\COMSOL63\Multiphysics).
License: Floating Network License, `license\license.dat` = `SERVER license.seas.harvard.edu ANY 27005` + USE_SERVER
(no LMCOMSOL_LICENSE_FILE env var). Shared institution pool (server v6.4 features).

Pool sizes seen 2026-12-04: COMSOL 13, COMSOLBATCH 13, STRUCTURALMECHANICS 2, MEMS 2, ACOUSTICS 2,
WAVEOPTICS 3, LLMATLAB 4. Solid-mechanics Floquet "Periodic Condition" needs one of SM/MEMS/ACO; on
2026-12-03 09:35 and 2026-12-04 00:28 all 6 were held by another user's cluster jobs -> FlexNet error -4
("Licensed number of users already reached") at model load. *BATCH features showed 0 in use even while
cluster batch jobs ran, so they are not an extra pool in practice.

Check (read-only): `"C:\Program Files\COMSOL\COMSOL63\Multiphysics\license\win64\lmutil.exe" lmstat -c 27005@license.seas.harvard.edu -f STRUCTURALMECHANICS` (repeat for MEMS, ACOUSTICS, COMSOL).
MPh 1.4.0 (tidy env) defaults to client-server -> comsolmphserver; logs in C:\Users\alber\.comsol\v63\logs\mphserver*.log.
Related: [[project_rib2_proposal]]
