#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 dag.py
node dag-independent.js
python3 rt.py
python3 cfmp.py
python3 mub.py
node wss.js
node wss-split.js
