#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

/* Data structures for graphs.
   We implement graphs as adjacency lists. */

typedef struct edge{
  int y;               /* adjacency info */
  struct edge *next;   /* next edge in the list */
} edge;

typedef struct {
  edge **edges;    /* edges[x] contains the destinations reachable in one step from x */ 
  int *degree;     /* Number of connection of each vertex*/
  int nvertices;   /* Number of vertices */
  int nedges;      /* Number of edges */
} graph; 

/* Initializes a graph with n vertices. The created graph has
   0 nedges, and the function allocates the memory for the
   edges and degree arrays.  */
int graph_init(graph *g, int n) {
  if (n <= 0) {
    fprintf(stderr, "graph_init failed, number of vertices n must be positive\n");
    return -1;
  }
  
  g->nvertices = n;
  g->nedges = 0;
  g->edges = calloc((size_t)n, sizeof(*g->edges));
  g->degree = calloc((size_t)n, sizeof(*g->degree));

  if (!g->edges || !g->degree) {
    free(g->edges);
    free(g->degree);
    *g = (graph){0};
    return -1; 
  }
  return 0; 
}

/* Inserts a directed edge into graph g that connects the vertices x and y. */
int insert_edge(graph *g, int x, int y) {
  if (x < 0 || x >= g->nvertices) {
    fprintf(stderr, "insert_edge failed, x must be in [0, g->nvertices)\n");
    return -1; 
  }

  if (y < 0 || y >= g->nvertices) {
    fprintf(stderr, "insert_edge failed, y must be in [0, g->nvertices)\n");
    return -1; 
  }

  
  edge *p = malloc(sizeof(*p));
  if (!p) return -1;

  p->y = y;
  p->next = g->edges[x];
  g->edges[x] = p;
  g->degree[x]++;
  g->nedges++;
  return 0; 
}

/* Prints the graph g on the screen. Every printed row contains
   the connection of that vertex, not the actual connections
   among edges.

   For example, 0: 2 -> 1 -> NULL means vertex 0 links to both 2 and 1 */
void print_graph(const graph *g) {
  for (int i = 0; i < g->nvertices; i++) {
    printf("Node %d with degree %d\n", i, g->degree[i]);
    printf("%d: ", i);
    edge *p = g->edges[i];
    while (p != NULL) {
      printf("%d -> ", p->y);
      p = p->next;
    }
    printf("NULL \n");
  }
}

/* Releases the memory of graph g */
void free_graph(graph *g) {
  for (int i = 0; i < g->nvertices; i++) {
    edge *p = g->edges[i];
    while (p != NULL) {
      void *next = p->next; 
      free(p);
      p = next; 
    }
  }
  free(g->edges);
  g->edges = NULL;
  free(g->degree);
  g->degree= NULL;
  g->nvertices = 0;
  g->nedges = 0; 
}

/* Creates a small toy graph, that can be used for some tests. */
int create_toy_graph(graph *g) {
  if (graph_init(g, 3) != 0) {
    fprintf(stderr, "graph_init failed\n");
    return -1; 
  }

  int toy[][2] = {{0,1}, {0,2}, {1,2}, {2,0}};
  int m = sizeof(toy)/sizeof(toy[0]);

  for (int i = 0; i < m; i++) {
    if (insert_edge(g, toy[i][0], toy[i][1]) != 0) {
      fprintf(stderr, "insert_edge failed\n");
      free_graph(g);
      return -1; 
    }
  }

  return 0; 
}

/* Generates a random graph with n vertices and m edges.
   Uses rand() as random number generator that is not
   the best, but for this function the randomness of
   the rng does not need to be exceptional. */
int generate_random_graph(graph *g, int n, int m, unsigned seed) {
  if (n < 2 || m < 0) return -1;

  if (graph_init(g, n) != 0) return -1;

  srand(seed);

  for (int i = 0; i < m; i++) {
    int x = rand() % n;
    int y = rand() % (n-1);
    if ( y >= x ) ++y; 

    if (insert_edge(g, x, y) != 0) {
      fprintf(stderr, "insert_edge failed\n");
      free_graph(g);
      return -1; 
    }
  }

  return 0; 
  
}


/* Compute PageRank on g with damping factor d in [0, 1).
   The caller supplies space in r for one double per vertex.
   Stop when the sum of absolute changes falls below tol.

   Return the iteration count on convergence, -1 on allocation
   failure, -2 if max_iter is reached without convergence, or
   -3 for invalid numerical arguments. On -2, r holds the last
   estimate. */
int pagerank(const graph *g, double d, double tol, int max_iter, double *r) {

  
  if (g->nvertices <= 0 || !isfinite(d) || d < 0 || d >= 1 ||
    !isfinite(tol) || tol <= 0 || max_iter < 1) {
    return -3;
  }

    
  int n = g->nvertices;
  int result = -2; // assume no convergence until proven otherwise

  size_t bytes = (size_t)n * sizeof(*r);
  double *r_new = malloc(bytes);
  if (!r_new) return -1; 

  for (int x = 0; x < n; x++) {
    r[x] = 1.0 / (double)n;
  }

  for (int iter = 0; iter < max_iter; iter++) {
    // compute the constant part of the stationary distribution 
    double dangling = 0;
    for (int x = 0; x < n; x++) {
      if (g->degree[x] == 0) dangling += r[x]; 
    }

    double base = (1.0 - d) / (double)n + d * dangling / n;
    for (int y = 0; y < n; y++) {
      r_new[y] = base; 
    }

    for (int x = 0; x < n; x++) {
      edge *p = g->edges[x];
      if (g->degree[x] == 0) continue; 
      double share = d * r[x]/g->degree[x];
      while (p != NULL) {
	r_new[p->y] += share;
	p = p->next;
      }
    }

    double diff = 0.0;
    for (int x = 0; x < n; x++) {
      diff += fabs(r[x] - r_new[x]);
    }

    memcpy(r, r_new, bytes);

    if (diff < tol) {
      result = iter+1;
      break;
    }
  }

  free(r_new);
  return result; 
}

int main(void) {

  graph g = {0};
  //create_toy_graph(&g);
  int m = 20;
  int nn = 10; 
  unsigned seed = 411u;
  if(generate_random_graph(&g, nn, m, seed) != 0) {
    fprintf(stderr, "generate_random_graph failed\n");
    return -1; 
  }

  print_graph(&g);

  int n = g.nvertices; 
  double *r = malloc((size_t)n * sizeof(*r));
  if (r == NULL) {
    fprintf(stderr, "Could not allocate the ranking vector\n");
    goto fail;
  }

    
  int max_iter = 10000;
  double d = 0.85;
  double tol = 1e-9;

  int result = pagerank(&g, d, tol, max_iter, r);

  if (result == -3) {
    fprintf(stderr, "Invalid pagerank arguments\n");
    goto fail;
  }

  if (result == -2) {
    fprintf(stderr, "pagerank did not converge\n");
    goto fail;
  }

  if (result == -1) {
    fprintf(stderr, "Could not allocate memory for the ranking vector\n");
    goto fail;
  }

  for (int x = 0; x < n; x++) {
    printf("%f, ", r[x]);
  }
  printf("\n");
  double sum = 0;
  for (int x = 0; x < n; x++) {
    sum += r[x];
  }
  printf("Sum: %f\n", sum);
  free_graph(&g);
  free(r);
  return 0;

 fail:
  free(r);
  free_graph(&g);
  return -1; 
}
