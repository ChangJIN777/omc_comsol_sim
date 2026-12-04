---
name: project-rib2-proposal
description: rib2 cell (edge-notch ellipse, omc_unitcell_rib2.mph) user decisions of 2026-12-03, implemented on In_dev (uncommitted at the time)
metadata:
  type: project
---

On 2026-12-03 the user approved and had implemented on In_dev a mechanics-only rib2 cell (`comsol/omc_unitcell_rib2.mph`, built from `comsol/omc_mechanical_livelink_rib2.m`). The user said they would commit it themselves after checking it.

User decisions:
- t is fixed at 250 nm, overridable with `rib2.fixed_t`. The thickness is part of the id.
- Minimum feature size is 40 nm.
- The mechanical gap is the COMPLETE one.
- Sentinels: -10000 / -9500, with a floor of -9000. Rib scores and ids are unchanged; a golden-id test pins them.
- The cubic diamond material is set at run time with `set_cubic_elasticity`. This physics change was approved for rib2 only.
- Optical backends are errors. The score is the GHz gap width, like the hole v6 mechanical term.
- The .m file is committed; the .mph is gitignored.

**Why:** rib2 uses the hole cell's parameter names. That is why it has the id prefix "rib2_", its own DB, and a template identity marker check (the string "omc_unitcell_rib2" inside the .mph). The .mph is not in git, so the pipeline must not depend on how it was saved.

**How to apply:**
- For future rib2 work, keep these decisions unless the user changes them.
- Next likely steps are optics (none exists yet: no EWFD, no Tidy3D builder) and raising the template's neigs if the trusted window is too narrow.
- See `docs/proposal_rib2_optimization.md` (header list).

Related: [[user-physicist-omc]], [[windows-cp1252-text-io]].
