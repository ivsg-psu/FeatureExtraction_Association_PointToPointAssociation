# Handoff — 2026-12-26 03:03 ET
Was doing: W014 (release) and W016 (install test); both finished. `PointToPointAssociation_2026_12_26` is published, and a stand-in repo installs and uses it.
Branch: claude/2026-12-26-release-records, from `origin/main` after MRG6. It holds records only (this file, the work queue, one line of `CLAUDE.md`). It needs no merge of its own: start the next work from it, or merge it with the next work.
Files touched (uncommitted): none after the commit.
Running now: nothing
Next step: none planned. No open cards, bugs, questions or tests; the next work is Sean's to name.
Open questions: none
Waiting on the user: nothing
Waiting on other repos: nothing (RepoCensus answered; no new requests)
Known limits, not bugs: a real mouse and the color window are untested (the two click functions were tested with made-up clicks); the 10% limit in `fcn_P2P_patchInferPrimitive` was tried only on made-up shapes and the two sample patches; 205 clones that are not public were not searched for callers of the old names.
Gotchas found this session: in `CLAUDE.md`, Conventions and Gotchas. L001 to L003 in the work queue wait for the kit's weekly review.
Commit message ready: none
Context not carried over: hidden test runs, in the work folder's `scratch\`: `claudeRun_releaseCheck.m` (the lab's release check, whole), `claudeRun_sections1.m` and `claudeRun_sections2.m` (the same tests in two halves), `claudeRun_oldVsNew.m` (functions before and after the renaming), `claudeRun_readme.m` (the README's examples and links), `claudeRun_menuAll.m` (all six demos), `claudeRun_siteDemo.m` (pictures of demo 6), `claudeRun_huntStraight.m` and `claudeRun_huntCircular.m` (the random comparisons), `claudeRun_coverage.m`, `claudeRun_debugOn.m`, `claudeRun_standInInstall.m` (install in a new stand-in repo; its call part still has a wrong barrel check) and `claudeRun_standInCalls.m` (the right calls, on the installed copy).
