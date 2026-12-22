# Release record for 0.1.0rc2

The first version prepared for PyPI. The scope is that of
[0.1.0rc1](release-0.1.0rc1.md), which holds the earlier evidence and was not published.

## Changes since 0.1.0rc1

- **The nested F test changed** (#20, PR #22). It no longer subtracts two nearly
  equal sums, so exactly tied features give p = 1. See the [tie study](ties.md).
- Packaging metadata, a self-contained README example and platform tests.

## Comparisons rerun with the new test

| Comparison | Result |
| --- | --- |
| Synthetic fixtures and automatic selection | pass; largest change in a recorded maximum error is about 5e-13 |
| [Stress study](stress-0.1.0rc2.csv) | seed 75108 now passes; 75111 still fails; rates unchanged |
| Spectrum study | pass |
| bladderbatch, one to three surrogates | pass |

The 1e-7 gate is unchanged, and the [known limitations](support.md#known-limitations) apply.

## Checks

CI must pass on the release commit before it is tagged:

- the test suite, Ruff and both archives in clean environments, with current and
  minimum dependencies (Linux x86-64);
- one built wheel on Linux, macOS and Windows with Python 3.11 to 3.14;
- the first README example, run as a user would.

Comparisons with R were run on Linux x86-64 only.

## Review

The maintainer reviewed and merged this release. No independent statistical
review has taken place.
