/*
  This file is part of p4est.
  p4est is a C library to manage a collection (a forest) of multiple
  connected adaptive quadtrees or octrees in parallel.

  Copyright (C) 2010 The University of Texas System
  Additional copyright (C) 2011 individual authors
  Written by Carsten Burstedde, Lucas C. Wilcox, and Tobin Isaac

  p4est is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2 of the License, or
  (at your option) any later version.

  p4est is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with p4est; if not, write to the Free Software Foundation, Inc.,
  51 Franklin Street, Fifth Floor, Boston, MA 02110-1301, USA.
*/

/* Two trees that touch only at an edge, with elements of different size there.
 *
 * All faces of the trees are on the domain boundary.  We verify that
 *  1. the corner iteration identifies the common edge, and no other,
 *     which can be checked on any number of processes, and
 *  2. the processes agree on the nodes they share in p8est_lnodes_new,
 *     which is only a meaningful check on three or more processes.
 */

#include <p8est_bits.h>
#include <p8est_ghost.h>
#include <p8est_iterate.h>
#include <p8est_lnodes.h>

/* Two unit cubes that share only the vertices 3 and 7, that is one edge.
 * It is edge 11 of the first tree and edge 8 of the second. */
static p8est_connectivity_t *
two_cubes_at_an_edge (void)
{
  const double        vertices[14 * 3] = {
    0, 0, 0, 1, 0, 0, 0, 1, 0, 1, 1, 0,
    0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1, 1,
    2, 1, 0, 1, 2, 0, 2, 2, 0,
    2, 1, 1, 1, 2, 1, 2, 2, 1
  };
  const p4est_topidx_t tree_to_vertex[2 * P8EST_CHILDREN] = {
    0, 1, 2, 3, 4, 5, 6, 7,
    3, 8, 9, 10, 7, 11, 12, 13
  };
  const p4est_topidx_t tree_to_tree[2 * P8EST_FACES] = {
    0, 0, 0, 0, 0, 0,
    1, 1, 1, 1, 1, 1
  };
  const int8_t        tree_to_face[2 * P8EST_FACES] = {
    0, 1, 2, 3, 4, 5,
    0, 1, 2, 3, 4, 5
  };
  const p4est_topidx_t zero = 0;
  p8est_connectivity_t *conn;

  conn = p8est_connectivity_new_copy (14, 2, 0, 0, vertices, tree_to_vertex,
                                      tree_to_tree, tree_to_face,
                                      NULL, &zero, NULL, NULL,
                                      NULL, &zero, NULL, NULL);
  /* find the common edge */
  p8est_connectivity_complete (conn);
  SC_CHECK_ABORT (p8est_connectivity_is_valid (conn), "Invalid connectivity");
  SC_CHECK_ABORT (conn->num_edges == 1, "Expected one common edge");
  return conn;
}

static int
refine_second_tree (p8est_t * p8est, p4est_topidx_t which_tree,
                    p8est_quadrant_t * quadrant)
{
  return which_tree == 1 && quadrant->level == 0;
}

/* The edges of two sides have the same index if and only if they coincide.
 * The only common edge of the two trees is parallel to the z axis. */
static void
check_corner_edges (p8est_iter_corner_info_t * info, void *user_data)
{
  int                *num_errors = (int *) user_data;
  int                 j, k;
  p8est_iter_corner_side_t *side0, *side1;

  if (info->sides.elem_count != 2) {
    return;
  }
  side0 = p8est_iter_cside_array_index_int (&info->sides, 0);
  side1 = p8est_iter_cside_array_index_int (&info->sides, 1);
  if (side0->treeid == side1->treeid) {
    return;
  }

  for (j = 0; j < P8EST_DIM; ++j) {
    for (k = 0; k < P8EST_DIM; ++k) {
      if ((side0->edges[j] == side1->edges[k]) != (j == 2 && k == 2)) {
        P4EST_LERRORF ("Tree corners %d and %d: edge directions %d and %d"
                       " have indices %d and %d\n",
                       side0->corner, side1->corner, j, k,
                       side0->edges[j], side1->edges[k]);
        ++*num_errors;
      }
    }
  }
}

/* If p shares n nodes with q, then q must share n nodes with p. */
static int
check_sharers (p8est_t * p8est, p8est_lnodes_t * lnodes)
{
  const int           size = p8est->mpisize;
  const int           rank = p8est->mpirank;
  int                 mpiret;
  int                 q;
  int                 num_errors = 0;
  int                *mine, *all;
  size_t              zz;
  p8est_lnodes_rank_t *lrank;

  mine = P4EST_ALLOC_ZERO (int, size);
  all = P4EST_ALLOC (int, size * size);
  for (zz = 0; zz < lnodes->sharers->elem_count; ++zz) {
    lrank = p8est_lnodes_rank_array_index (lnodes->sharers, zz);
    mine[lrank->rank] = (int) lrank->shared_nodes.elem_count;
  }
  mpiret = sc_MPI_Allgather (mine, size, sc_MPI_INT, all, size, sc_MPI_INT,
                             p8est->mpicomm);
  SC_CHECK_MPI (mpiret);

  for (q = 0; q < size; ++q) {
    if (mine[q] != all[q * size + rank]) {
      P4EST_LERRORF ("Shares %d nodes with process %d, which shares %d\n",
                     mine[q], q, all[q * size + rank]);
      ++num_errors;
    }
  }
  P4EST_FREE (mine);
  P4EST_FREE (all);
  return num_errors;
}

int
main (int argc, char **argv)
{
  int                 mpiret;
  int                 num_errors = 0, global_errors;
  sc_MPI_Comm         mpicomm = sc_MPI_COMM_WORLD;
  p8est_connectivity_t *conn;
  p8est_t            *p8est;
  p8est_ghost_t      *ghost;
  p8est_lnodes_t     *lnodes;

  mpiret = sc_MPI_Init (&argc, &argv);
  SC_CHECK_MPI (mpiret);
  sc_init (mpicomm, 1, 1, NULL, SC_LP_DEFAULT);
  p4est_init (NULL, SC_LP_DEFAULT);

  /* one element in the first tree and eight in the second */
  conn = two_cubes_at_an_edge ();
  p8est = p8est_new (mpicomm, conn, 0, NULL, NULL);
  p8est_refine (p8est, 0, refine_second_tree, NULL);
  p8est_partition (p8est, 0, NULL);
  ghost = p8est_ghost_new (p8est, P8EST_CONNECT_FULL);

  p8est_iterate (p8est, ghost, &num_errors, NULL, NULL, NULL,
                 check_corner_edges);

  /* with debugging enabled, this call has internal checks of its own */
  lnodes = p8est_lnodes_new (p8est, ghost, 1);
  num_errors += check_sharers (p8est, lnodes);

  mpiret = sc_MPI_Allreduce (&num_errors, &global_errors, 1, sc_MPI_INT,
                             sc_MPI_SUM, mpicomm);
  SC_CHECK_MPI (mpiret);
  SC_CHECK_ABORT (global_errors == 0, "Trees touching only at an edge");

  p8est_lnodes_destroy (lnodes);
  p8est_ghost_destroy (ghost);
  p8est_destroy (p8est);
  p8est_connectivity_destroy (conn);
  sc_finalize ();

  mpiret = sc_MPI_Finalize ();
  SC_CHECK_MPI (mpiret);

  return 0;
}
