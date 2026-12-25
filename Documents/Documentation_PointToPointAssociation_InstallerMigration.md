# Design: moving the demo to the current lab installer

**Status:** DESIGN, 2026-12-25, drafted by Claude (work item W005, decision D006). No code has been changed.

## Review now

- Section 3, the six changes of Part 1 (Q005).
- Section 6, what the test would download (Q006).

## 1. What it is for

The demo has its own installer from 2023. It fetches DebugTools and PathClass at fixed 2023 versions, and leaves out GeometryClass, which the circular collision check needs. The current installer reads one list, `dependencies.json`, and fetches the latest release of each library.

## 2. What was found

| Finding | Where |
|---|---|
| The repo follows no template version: 2023 zip-style installer | `script_demo_PointToPointAssociation.m:28-60`, `:563-988` |
| The functions call GeometryClass (1 function) and PathClass (3 functions) | `fcn_Patch_checkCollisions.m:305`; `fcn_Points_plotLaneMarkers.m:74-78`, `fcn_Points_plotTrajectoryFromPath.m:74-78`, `fcn_Points_checkInputsToFunctions.m:263` |
| No function or test calls DebugTools; only the old installer does | search for `fcn_DebugTools_` |
| The demo stops in the middle for typed input and mouse clicks | `script_demo_PointToPointAssociation.m:179`, `:204` |
| The current template is release v1.10, with bootstrap v1.8 | Templates repo, `script_demo_Templates.m` |

## 3. Part 1: the installer (needed for W005)

| # | File | Change | Why |
|---|---|---|---|
| 1 | `script_demo_PointToPointAssociation.m` | Replace the 2023 install code with the template's settings sections and its bootstrap block, copied word for word. The demo's own examples stay as they are. | D006 |
| 2 | `script_demo_PointToPointAssociation.m` | Skip the example that needs mouse clicks when MATLAB runs without a person (`matlab -batch`), so the demo can be tested. | The demo cannot run hidden today |
| 3 | `script_demo_PointToPointAssociation.m` | Line 455: count set B's unmatched points, not set A's twice. | Known mistake (W008) in a file being changed |
| 4 | `Installer/fcn_DebugTools_autoInstallRepos.m` | New: the installer, copied word for word from the Templates repo. | The bootstrap needs it |
| 5 | `dependencies.json` | Take DebugTools off the list; keep GeometryClass and PathClass. The installer still installs DebugTools for its own use. | Template v1.8: list DebugTools only when the repo's own code calls it |
| 6 | `README.md` | Correct the install steps and the dependency list; name the two MATLAB toolboxes and MATLAB R2025b. | They describe the 2023 installer |

## 4. Part 2: the rest of the template (optional)

A demo menu, the demo's examples rewritten as step-by-step panels with one explanation file each, a `Data/` folder, and the template's README sections. This is most of the work, and W005 does not need it. Until it is done, the demo's header names the bootstrap version only, not a template release.

## 5. Risks, and what would show them

- **Newer libraries may have changed.** PathClass moves from a 2023 version to the latest, so a function this repo calls may have a new name or new inputs. Test: after the install, call each function in section 2 with the real libraries.
- **The circular collision answers may differ from the stand-in's.** Until now that test ran with a stand-in for GeometryClass. Test: run both on the same cases and compare.

## 6. Plan

1. Make the approved changes.
2. Run the demo hidden from a clean start. It downloads DebugTools, GeometryClass, PathClass and any library those list themselves, from the lab's GitHub releases, into `Utilities/` (git-ignored).
3. Run the tests that need no person, split over several hidden MATLABs.
4. Sean runs the demo once, for the part that needs mouse clicks.

## Tests for the user

(none yet; the demo run in section 6, step 4, gets its T-number when it is ready)

## Open questions

### Question list

**Q005.** How much of this list should Claude do? (A) *Recommended:* Part 1 only (section 3). (B) Parts 1 and 2 (sections 3 and 4). (C) Neither yet: Sean comments on the list first.

**Q006.** May Claude's test download the libraries (section 6, step 2)? (A) *Recommended:* yes. (B) No: Sean runs the demo, and Claude tests with what it installed.

## Change log

- 2026-12-25 12:06 AM, Claude: first draft, from a read-only survey of the repo and the Templates repo.

## Sources

- Templates repo (`ivsg-psu/Errata_MATLAB_Templates`): `README.md`, "Updating an existing repo" and "Release notes"; `script_demo_Templates.m`.
