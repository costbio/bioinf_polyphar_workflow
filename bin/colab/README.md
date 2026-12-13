# Docking on a Colab GPU

These four scripts run `polyphar dock-worker` on a Colab GPU VM through
[`google-colab-cli`](https://pypi.org/project/google-colab-cli/), for a host with no GPU of
its own.

Nothing long-running is ever a child of the kernel — the websocket drops. `launch.py`
starts the worker under `nohup` and returns; `poll.py` reads progress afterwards, and those
polls are also what stops Colab reclaiming the VM.

## The round trip

On the host, in the run folder:

    export POLYPHAR_VERSION=1.1
    bin/polyphar-docker dock-export --bundle 07_docking/export/<name> \
        --max-units N --engine unidock --engine-version 'Uni-Dock 1.2.0'
    tar czf bundle.tgz -C 07_docking/export <name>

Size `N` to one session: at ~0.18 s/ligand a 1,960-ligand unit is about six minutes, so
~200 units is a 20-hour session.

Upload the bundle and the Pushover credentials, then run the four steps:

    colab upload bundle.tgz /content/bundle.tgz -s <session>
    colab upload ~/.polyphar/pushover.env /content/pushover.env -s <session>

    export POLYPHAR_COMMIT=$(git rev-parse HEAD)     # must be the commit that exported
    colab exec -f bin/colab/setup.py  --timeout 3600 --env POLYPHAR_COMMIT=$POLYPHAR_COMMIT
    colab exec -f bin/colab/launch.py --timeout 600
    colab exec -f bin/colab/poll.py   --timeout 300  # repeat
    colab upload have.txt /content/have.txt          # what you already hold
    colab exec -f bin/colab/fetch.py  --timeout 600  # repeat, alongside the poll

`have.txt` is one `<label>/r<i>` per line — the units already on the host:

    ( cd 07_docking/export/<name>/results && ls -d */replicates/*.done ) \
        | sed 's#/replicates/#/#; s#\.done$##' > have.txt

`fetch.py` tars only the finished units missing from that list and prints
`FETCH units=<n>`; `units=0` means nothing to download. Otherwise pull
`/content/outbox.tgz` and merge:

    tar xzf outbox.tgz -C 07_docking/export/<name>
    bin/polyphar-docker dock-merge --bundle 07_docking/export/<name>

`dock-merge` verifies each unit's key, recomputes what is outstanding and never replaces a
draw already on record, so it is safe to run repeatedly against a bundle still filling up.
Only `results/` travels home; receptors and the library are re-read from the run folder.

## Four rules

- **`POLYPHAR_COMMIT` must be the commit that produced the bundle.** Unit keys record the
  code version, so a worker on different code produces draws `dock-merge` cannot vouch for.
  `setup.py` refuses to run without it.
- **Do not export a second bundle before merging the first.** Both would hold the same
  units, both would be worked, and the second merge's draws are dropped.
- **Fetch on every poll, not once at the end.** A unit already on the host cannot be lost
  to a reclaimed VM, so losing the session costs one poll interval instead of everything
  drawn since it started. Selection is recomputed from `have.txt` each time and nothing is
  marked on the VM, so a dropped download is simply retried. `--env FETCH_FORCE=1` on the
  last call also collects `worker.json` and the worker's log.
- **Credentials go as a file, never through `colab exec --env`.** colab-cli records request
  bodies in its own log at DEBUG level, where an argument-passed token can end up.
  `launch.py` refuses to start without both keys, because a detached worker that cannot
  notify runs for up to 20 hours and tells you nothing; `--env ALLOW_SILENT=1` overrides.

Pushover comes from both ends: the worker notifies start, 5/25/50/75 % and finish from the
VM, and the wrapper notifies the phases the worker does not exist during — export, upload,
launch, finished, merged, and any failure. A failed poll prints and says the worker is
detached, so silence means the wrapper itself died, nothing else.

Watch the unit balance: an A100 burns Colab units faster than an L4 for work that is not
compute-bound, and this work is not. `setup.py` prints the GPU it was given.
