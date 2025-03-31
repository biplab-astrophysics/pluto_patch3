#include "pluto.h"

// Function to create a new node
kd_node* CreateNode(double point[3], int index)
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

// Function to insert a point into the k-d tree
void KDInsert(kd_node** root, double point[3], int index, int depth)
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

// Function to find the nearest neighbor to a given point in the k-d tree
void NearestNeighbor(kd_node* root, double target[3], kd_node** nearest, double* best_dist, int depth)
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

void FreeKDTree(kd_node* head) 
{
  if (head == NULL) return;

  FreeKDTree(head->left);
  FreeKDTree(head->right);
  
  free(head);
}
