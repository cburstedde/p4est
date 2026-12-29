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

/* Trees that touch only at an edge, with elements of different size there.
 *
 * We use the connectivity p8est_connectivity_new_edge_corner.  Its trees 0
 * and 1 share one edge and nothing else, and its trees 0 and 2 share one
 * corner and nothing else.  All tree faces are on the domain boundary.
 * We verify that
 *  1. the corner iteration identifies the common edge, and no other,
 *     which can be checked on any number of processes, and
 *  2. the processes agree on the nodes they share in p8est_lnodes_new,
 *     which is only a meaningful check on three or more processes.
 */

#include <p8est_bits.h>
#include <p8est_ghost.h>
#include <p8est_iterate.h>
#include <p8est_lnodes.h>

static int
refine_second_tree (p8est_t * p8est, p4est_topidx_t which_tree,
                    p8est_quadrant_t * quadrant)
{
  return which_tree == 1 && quadrant->level == 0;
}

/* The edges of two sides have the same index if and only if they coincide.
 * The only common edge is the one between trees 0 and 1, which is parallel
 * to the z axis in both.  Trees 0 and 2 meet at a corner and share no edge. */
static void
check_corner_edges (p8est_iter_corner_info_t * info, void *user_data)
{
  int                *num_errors = (int *) user_data;
  int                 j, k;
  int                 shared_edge;
  p8est_iter_corner_side_t *side0, *side1;

  if (info->sides.elem_count != 2) {
    return;
  }
  side0 = p8est_iter_cside_array_index_int (&info->sides, 0);
  side1 = p8est_iter_cside_array_index_int (&info->sides, 1);
  if (side0->treeid == side1->treeid) {
    return;
  }
  shared_edge = side0->treeid != 2 && side1->treeid != 2;

  for (j = 0; j < P8EST_DIM; ++j) {
    for (k = 0; k < P8EST_DIM; ++k) {
      if ((side0->edges[j] == side1->edges[k]) !=
          (shared_edge && j == 2 && k == 2)) {
        P4EST_LERRORF ("Trees %lld and %lld, corners %d and %d:"
                       " edge directions %d and %d have indices %d and %d\n",
                       (long long) side0->treeid, (long long) side1->treeid,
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

  /* one element each in trees 0 and 2, and eight in tree 1 */
  conn = p8est_connectivity_new_edge_corner ();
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
