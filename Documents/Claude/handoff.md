# Handoff — 2026-12-24
Was doing: setup (bc-setup), then the first job: four bugs shown by a failing test, fixed and retested (B001 to B004 in `work_queue.md`, Item notes).
Branch: claude/2026-12-24-kit-add (commits: see git log). It holds the setup files and the fixes; Sean is asked to merge it, then to publish the first release (W003).
Files touched (uncommitted): none after the commit.
Running now: nothing
Next step: after the merge, a new branch from `origin/main`; then W005 (one list of libraries) and W010 (the straight collision test fails its first check, an old fault in the test).
Open questions: Q003 (units and axes), in `work_queue.md`.
Waiting on the user: the merge and the release.
Gotchas found this session: in `CLAUDE.md`, Gotchas. The GeometryClass library is not installed here: the circular collision test ran with a stand-in in the work folder's `scratch\standin\`, so its collision answers are not checked against the real library.
Commit message ready: the merge message and the release notes are in the work folder, `commits\PointToPointAssociation\`.
Context not carried over: hidden test runs use `scratch\runTests.m` and `scratch\claudeRun_tests1.m` to `claudeRun_tests3.m` in the work folder.
