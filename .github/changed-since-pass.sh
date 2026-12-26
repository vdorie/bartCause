#!/usr/bin/env bash
# Writes run=false to $GITHUB_OUTPUT when a scheduled run has nothing to test:
# this workflow's scheduled run before it passed, and no file but documents and
# benchmarks differs from that one's commit. After a red run the next
# therefore runs, changed or not: a new version of a dependency breaks a run
# without a change here. A run with nothing to test passes too, and the next
# compares with its commit, which holds the same code. Without an answer from
# GitHub, or with a commit the history lacks, run=true.
#
#   changed-since-pass.sh [always]   always: run=true whatever changed
#
# A dispatch always runs; on a pull request run=false, since that run only shows
# that the workflow can be read. Needs the full history, and GH_TOKEN.

set -eu

run=true
case $GITHUB_EVENT_NAME in
  pull_request) run=false ;;
  schedule)
    # owner/repo/.github/workflows/<file>@<ref>
    file=${GITHUB_WORKFLOW_REF%%@*}
    last=$(gh run list --repo "$GITHUB_REPOSITORY" --workflow "${file##*/}" \
      --event schedule --status completed --limit 1 --json headSha,conclusion \
      --jq '.[] | select(.conclusion == "success").headSha') || last=
    echo "the run before passed on: ${last:-no, or none found}"
    if [ "${1-}" != always ] && [ -n "$last" ] && git diff --quiet "$last" HEAD -- \
      . ':!docs' ':!TODO' ':!*.md' ':!benchmarks'; then
      run=false
    fi
    ;;
esac
echo "run=$run" | tee -a "$GITHUB_OUTPUT"
