/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \file
 * \brief Simple 3D k-d tree implementation for spatial search.
 *
 * This module implements a lightweight k-d tree (k = 3) used for
 * efficient spatial indexing and nearest-neighbor queries.
 *
 * The structure supports:
 * - Recursive construction via point insertion
 * - Axis-aligned binary splitting (cycling over x, y, z)
 * - Brute-force guided nearest-neighbor search with pruning
 * - Full recursive deallocation
 *
 * Key characteristics:
 * - Static 3D points stored in nodes
 * - No balancing (tree may become skewed depending on insertion order)
 * - Designed for moderate-sized datasets (e.g., clump centroids,
 *   particle samples, or grid-based feature points)
 *
 * Distance metric:
 * Standard Euclidean distance in 3D is used for nearest-neighbor search.
 *
 * \author A. Mandal
 * \date   Maech 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
kd_node* CreateNode(double point[3], int index)
/*!
 * Allocates and initializes a k-d tree node.
 *
 * Stores a 3D point and an associated integer index.
 * Child pointers are initialized to NULL.
 *
 * \param [in] point  3D coordinate
 * \param [in] index  associated data index
 * \return pointer to newly allocated node
 *********************************************************************** */
{
  int i;
  
  kd_node* node = (kd_node*)malloc(sizeof(kd_node));
  
  if (node){
    for (i = 0; i < 3; i++){
      node->point[i] = point[i];
    }
    node->index = index;
    node->left = node->right = NULL;
  }
  return node;
}


/* ********************************************************************* */
void KDInsert(kd_node** root, double point[3], int index, int depth)
/*!
 * Inserts a point into the k-d tree using recursive axis partitioning.
 *
 * At each recursion level, the splitting axis cycles through:
 * x → y → z → x → ...
 *
 * Points are inserted into the left or right subtree depending on
 * comparison along the current axis.
 *
 * \param [in,out] root   pointer to root node
 * \param [in]     point  3D coordinate to insert
 * \param [in]     index  associated index
 * \param [in]     depth  recursion depth (controls split axis)
 *********************************************************************** */
{
  if (*root == NULL){
    *root = CreateNode(point, index);
    return;
  }

  int axis = depth % 3;

  if (point[axis] < (*root)->point[axis]){
    KDInsert(&(*root)->left, point, index, depth + 1);
  }else{
    KDInsert(&(*root)->right, point, index, depth + 1);
  }
}


/* ********************************************************************* */
void NearestNeighbor(kd_node* root, double target[3],
                     kd_node** nearest, double* best_dist, int depth)
/*!
 * Finds the nearest neighbor of a target point in the k-d tree.
 *
 * The search uses recursive traversal with pruning:
 * - Always explores the subtree containing the target first
 * - Visits the opposite branch only if the splitting hyperplane
 *   distance is smaller than the current best distance
 *
 * Distance metric is Euclidean squared distance.
 *
 * \param [in]     root       current node
 * \param [in]     target     query point
 * \param [in,out] nearest    pointer to best node found
 * \param [in,out] best_dist  current best squared distance
 * \param [in]     depth      recursion depth (selects axis)
 *********************************************************************** */
{
  if (root == NULL) return;

  int i;
  int axis = depth % 3;
  double dist = 0;

  for (i = 0; i < 3; i++) {
    dist += pow(root->point[i] - target[i], 2);
  }

  if (dist < *best_dist) {
    *best_dist = dist;
    *nearest = root;
  }

  double point_dist = target[axis] - root->point[axis];
  point_dist *= point_dist;

  if (target[axis] < root->point[axis]){
    NearestNeighbor(root->left, target, nearest, best_dist, depth + 1);
    
    if (point_dist < *best_dist){
      NearestNeighbor(root->right, target, nearest, best_dist, depth + 1);
    }
  }else{
    NearestNeighbor(root->right, target, nearest, best_dist, depth + 1);
    
    if (point_dist < *best_dist){
      NearestNeighbor(root->left, target, nearest, best_dist, depth + 1);
    }
  }
}

/* ********************************************************************* */
void FreeKDTree(kd_node* head)
/*!
 * Recursively frees all nodes of the k-d tree.
 *
 * Performs post-order traversal to safely release memory.
 *
 * \param [in] head  root of the k-d tree
 *********************************************************************** */
{
  if (head == NULL) return;

  FreeKDTree(head->left);
  FreeKDTree(head->right);
  
  free(head);
}
