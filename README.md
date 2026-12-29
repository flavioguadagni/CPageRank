# PageRank in C

A small example of computing PageRank by power iteration on a directed graph
stored as adjacency lists.

Build and run with a C17 compiler.

```sh
cc -std=c17 -O2 pagerank.c -o pagerank -lm
./pagerank
```

The program prints a random graph with 10 vertices and 20 edges, followed
by the scores in vertex order and their sum. To experiment, change the
graph size, seed or damping factor in `main`.

https://en.wikipedia.org/wiki/PageRank
