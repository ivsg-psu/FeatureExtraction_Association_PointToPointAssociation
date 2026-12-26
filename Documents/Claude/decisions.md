# Decisions: PointToPointAssociation
<!-- Kit v0.9. Append-only: add entries at the bottom; never edit an old one. To change a decision, add a new entry that says "supersedes D###". Decisions in the words of the person who made them. -->

## Entry format

```
## D### · YYYY-MM-DD HH:MM ET · <who decided>
<What was decided.>  ← <Q-ID or S-ID it answers, if any>
Why: <reason>
Affects: <W-IDs, files, skills>
```

---

## D001 · 2026-12-24 · Sean Brennan (sbrennan@psu.edu)
Set up this repo from Claude_BrennanStarterKit with profiles core, matlab.
Why: uniform behavior across projects.
Affects: CLAUDE.md, .claude/, Documents/Claude/.

## D002 · 2026-12-24, by 11:00 PM ET · Sean Brennan (clicked in the Kit's chat, passed on by the Kit's session)
The three goals G1 to G3 are right; the "(draft)" marks come off.  ← Q001
Why: not given.
Affects: work_queue.md.

## D003 · 2026-12-24, by 11:00 PM ET · Sean Brennan (clicked in the Kit's chat, passed on by the Kit's session)
The first GitHub release comes after the two circular-collision fixes.  ← Q002
Why: the first release then holds no known broken function (the option's text).
Affects: W001, W002, W003.

## D004 · 2026-12-24, by 11:00 PM ET · Sean Brennan (clicked in the Kit's chat, passed on by the Kit's session)
First job, "test, then fix": a small failing test first, then fix only what the test confirms. W001 and W002, then W004 and W006, then the rest of the list.
Why: not given.
Affects: W001, W002, W004, W006.

## D005 · 2026-12-25 00:05 ET · Sean Brennan (clicked in this session)
Point sets are in meters, x east and y north; the vehicle's x is forward and its y is left.  ← Q003
Why: not given.
Affects: CLAUDE.md, W008.

## D006 · 2026-12-25 00:05 ET · Sean Brennan (clicked in this session)
The demo moves to the current lab installer, which reads `dependencies.json`: one list, latest releases.  ← Q004
Why: one list, latest releases (the option's text).
Affects: W005, script_demo_PointToPointAssociation.m, dependencies.json.

## D007 · 2026-12-25, about 00:07 ET · Sean Brennan (clicked in this session)
Do both parts of the installer change list: the new installer, and the rest of the lab template (demo menu, panel demos with explanation files, README sections).  ← Q005
Claude's test may download the lab's libraries into `Utilities/`.  ← Q006
Why: not given.
Affects: W005, Documents/Documentation_PointToPointAssociation_InstallerMigration.md.

## D008 · 2026-12-25 00:35 ET · Sean Brennan (in the Kit's chat, quoted by the Kit's session)
Work unattended for the rest of the night and perhaps into the next day: "let's hold off on the merges until after Sean returns. Each commit can be added to the same merge."
Why: Sean is away.
Affects: W005, W013.

## D009 · 2026-12-25, about 15:20 ET · Sean Brennan (clicked in this session)
The demo menu and the five demos are "All clear and readable".  ← T001
Affects: W005; the draft marks come off.

## D010 · 2026-12-25, about 15:20 ET · Sean Brennan (clicked in this session)
Write the rectangle fit of `fcn_Patch_inferPrimitive`.  ← Q007
Affects: W015. Which numbers describe a rectangle: Q009.

## D011 · 2026-12-25, about 15:20 ET · Sean Brennan (typed in this session)
"Add input option to show points, but default is to keep them hidden"  ← Q008
Affects: `fcn_Patch_plotPatch`.

## D012 · 2026-12-25 15:21 ET · Sean Brennan (typed in this session)
"for PointToPoint, the repo isn't yet following the template form. For example, there's multiple scripts at the root folder"
Affects: W009 (leftover files, now in `Archive/`), W014 (what still differs).

## D013 · 2026-12-25 15:48 ET · Sean Brennan (answered in this session)
A rectangle is described by "Center, size, angle": xCenter, yCenter, length, width, angle.  ← Q009
Affects: W015.

## D014 · 2026-12-25, by 23:06 ET · Sean Brennan (clicked in this session)
The tests run in the lab's own runner, `fcn_DebugTools_testRepoForRelease`; the test scripts are repaired to suit it.  ← Q010
Why: not given.
Affects: W007, the test scripts, README.md ("Making a release").

## D015 · 2026-12-25 23:55 ET · Sean Brennan (typed in this session)
"If there are not many bugs, let's fix all of them within this same merge. It is unclear if Claude is testing for bugs comprehensively in this repo. If not, Sean suggests doing so."  ← Q011
Affects: B011 to B025, all fixed in MRG6 (work_queue.md, Item notes).

## D016 · 2026-12-25 23:54 ET · Sean Brennan (typed in this session)
On demo 6: "Avoid use of dotted lines in demos", since Sean cannot tell whether they are painted dashes; painted dashes follow "10ft dash length, 20ft gap, repeated", with the pavement drawn; what should look solid is grey. The drive goes through the layout of panel 5, "one of the physical tests Sean did". "[P]lease try to use axis equal to avoid artificial distortions." A red arrow points out the moved barrel.
Affects: script_demo_PointToPointAssociation_constructionSite.m, CLAUDE.md (Conventions), L001, L002.

## D017 · 2026-12-26 00:55 ET, and about 01:05 ET · Sean Brennan (typed, then clicked, in this session)
"[P]erhaps a shorter stub name should be used, such as P2P? In any case, the functions inside should have form: fcn_P2P_<etc>", with `fcn_P2P_points<etc>` and `fcn_P2P_patch<etc>`. P2P also replaces the long name in the demos and the environment flags; the GitHub repo, its releases and the README title keep the long name.  ← Q014
Why: the functions did not follow the template standard, and the repo's name is long.
Affects: W014, every function, test, demo and explanation file; the release check is now called with '_P2P_'.

## D018 · 2026-12-26, about 01:05 ET · Sean Brennan (typed in this session)
The renamed functions take their options as in the template (Name=Value), and the old names are gone: "Sean just checked with RepoCensus, and there are presently no known callers to this repo."  ← Q015 (B). This also settles Q012: the time is the option TimeHorizon, and nothing waits for typed input.
Affects: W014. Not covered by RepoCensus's search: 205 clones that are not public.

## D019 · 2026-12-26, about 01:05 ET · Sean Brennan (typed in this session)
Painted lane dashes: "it is a 10 ft painted stripe followed by 30 ft gap, forming a repeating 40-foot cycle (a 1:3 ratio)".  ← Q013. Supersedes the 20 ft gap in D016; the rest of D016 stands.
Affects: script_demo_P2P_constructionSite.m, CLAUDE.md (Conventions).

## D020 · 2026-12-26 00:55 ET · Sean Brennan (typed in this session)
Demo 6 "looks good overall" (← T002). "Sean would like this next merge to be the last one prior to next release, and to be bug free, complete all possible to-do items, and be at good form."
Affects: MRG6, the next release.
