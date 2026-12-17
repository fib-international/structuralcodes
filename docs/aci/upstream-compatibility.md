# Upstream compatibility

The ACI work follows upstream development on the existing feature branch. The last tested merge brought 12 commits through `d0b8a60` into `fa5f5e1`. The [benchmark record](verification/benchmarks.md) identifies the numerical checks.

## Repeat the merge

Start on the feature branch with a clean working tree. Confirm that `upstream` points to fib-international/structuralcodes and `origin` to the intended fork. Review incoming changes before merging.

~~~sh
git status --short --branch
git fetch upstream dev
git log --oneline HEAD..upstream/dev
git diff --stat HEAD...upstream/dev
git merge --no-ff --no-commit upstream/dev
~~~

Review the merged result against both parents. In particular, check the law registry, gross stiffness, equilibrium method signatures and result conventions. Run both [regression suites](verification/methodology.md), then check the documentation from the repository root with the dependencies in `docs/requirements.txt` and Ruff version in the makefile.

~~~sh
python -m ruff check structuralcodes tests
python -m ruff format --check structuralcodes tests
python -m sphinx -b html docs docs/_build/html
~~~

Record the tested revisions and any change to assumptions before publishing. A push to the source branch also updates its open pull request.

## Compatibility change in this merge

Upstream change #404 made the fixed-pivot helper private. The slab regression now calls `calculate_bending_strength(theta=0, n=0)`. It uses the returned strain, curvature, force and moment to check equilibrium. Keep this public boundary when updating tests.
