# GPU5040 trial history

Read the SQLite registry maintained by the GPU5040 search worker. With no arguments the command reads `history.sqlite3` under `GPU5040_SHARED_ROOT`, or under `gpu5040` in the XDG state directory. The database must be external to the repository and have schema version 1.

```sh
trureturing-gpu5040-history --history-db /path/to/history.sqlite3 --status completed --limit 100
trureturing-gpu5040-history --history-db /path/to/history.sqlite3 --dimension 13
```

The JSON result contains the path and four arrays: trials, champions, verifications and legacy imports. Each table is ordered by descending row ID. The positive limit applies to each array. Status and dimension apply to the trial rows. An absent database yields an empty result without creating a file. Invalid input exits 2.

The historical `trial_history.py` command in the search guide supplies the comparison interface. CI exercises it on the same version-1 database as the released reader. The six verification rows come from the published certificates, which preserve the records by candidate digest and UTC. Constructed trial rows exercise filtering independently of those recorded measurements. Verus checks the schema predicate, limit predicate and trial filter selection used by the CLI. SQLite read-only access, path resolution, JSON decoding and the file contents supply the external inputs. [Historical operator entry](https://github.com/the-omega-institute/trureturing/pull/6408) · [Verification records](https://github.com/the-omega-institute/trureturing/pull/8203)
