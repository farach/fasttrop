# Publishing fasttrop documentation

The pkgdown workflow keeps the release site at the existing root URL.
Main builds and manual **dev** runs update only `/dev/`. Pull requests
build a preview without write permissions. The pre-CRAN root remains
available until the first accepted release.

## How a release reaches the website

GitHub Actions checks the CRAN source index at 02:41, 08:41, 14:41 and
20:41 UTC. It waits until fasttrop is listed. It then selects the
published GitHub release tagged `vX.Y.Z` for that exact version. If that
version has a submission workflow, its SHA-256 must match the source
archive attached to the release.

A disposable checkout of the release supplies the package and articles.
The site build updates the installation section for CRAN and adds a
Versions menu. It leaves the tagged source, submitted archive and source
repository unchanged. A release marker on the generated page
distinguishes the first accepted build from the 0.7.2 preview with the
same version badge.

The publish job rechecks CRAN before writing to the root of `gh-pages`
and preserves `/dev/`. Pages continues to serve that branch. Subsequent
checks skip an already published version. A missing release, mismatched
archive, older CRAN version or unreadable homepage stops the update.

## Checking the workflow

Run **pkgdown** on **main** with **target** set to **check** to inspect
the decision without deploying. Choose **stable** to repeat the guarded
check and publish an eligible release from main. Check both the version
and installation instructions on the
[homepage](https://farach.github.io/fasttrop/).

`python3 -B .github/test_cran_site.py` runs offline tests.
`python3 -B .github/cran_site.py` runs the read-only check against CRAN
and the public website. It needs GitHub CLI when an update is due.

GitHub can delay scheduled checks or disable them after 60 days of
inactivity in a public repository. See [GitHub’s scheduling
documentation](https://docs.github.com/en/actions/reference/workflows-and-actions/events-that-trigger-workflows#schedule).
