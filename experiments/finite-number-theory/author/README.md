# Segmented Erdős–Woods search in C

Run the commands from this directory. The two-position example reproduces the five pairs up to 2,000. Compare them with the [independent Python grouping search](../erdos850.py).

| Reproduction command | Original investigation |
| --- | --- |
| `cc -std=c11 -O3 erdos850.c -o woods && ./woods --steps 2 --limit 2000` | [Source](https://github.com/the-omega-institute/trureturing/pull/8711) |
