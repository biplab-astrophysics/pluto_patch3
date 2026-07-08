/* ///////////////////////////////////////////////////////////////////// */
/*!
 * \file
 * \brief Hash table implementation for fast lookup of clump IDs.
 *
 * This module provides a lightweight integer hash table used to map
 * clump identifiers ("acc" values) to array indices. It is primarily
 * used in clump identification, merging, and neighbor-search operations
 * where frequent lookup of clump indices is required.
 *
 * The implementation uses:
 * - Jenkins hash function for uniform key distribution
 * - Open addressing with linear probing for collision resolution
 *
 * Key characteristics:
 * - Integer-only keys and values
 * - Fixed-size table allocated at initialization
 * - Simple linear probing (no chaining)
 * - Designed for performance in large-scale clump merging workflows
 *
 * Limitations:
 * - No dynamic resizing
 * - Assumes relatively sparse collisions (load factor < ~0.7 recommended)
 * - Key value 0 is reserved as "empty slot"
 *
 * \author A. Mandal
 * \date   March 15, 2024
 */
/* ///////////////////////////////////////////////////////////////////// */

#include "pluto.h"

/* ********************************************************************* */
uint32_t jenkins_hash(uint32_t key)
/*!
 * Computes a 32-bit hash of an integer key using Jenkins mixing function.
 *
 * The function applies a sequence of bit shifts, additions, and XOR
 * operations to achieve good avalanche properties and reduce clustering.
 *
 * \param [in] key  input integer key
 * \return hashed 32-bit value
 *********************************************************************** */
{
    key = (key + 0x7ed55d16) + (key << 12);
    key = (key ^ 0xc761c23c) ^ (key >> 19);
    key = (key + 0x165667b1) + (key << 5);
    key = (key + 0xd3a2646c) ^ (key << 9);
    key = (key + 0xfd7046c5) + (key << 3);
    key = (key ^ 0xb55a4f09) ^ (key >> 16);
    return key;
}

/* ********************************************************************* */
int HashFunction(int key, int table_size)
/*!
 * Maps a key to a hash table index.
 *
 * The Jenkins hash is first applied to the key, and the result is
 * reduced modulo the table size.
 *
 * \param [in] key         integer key
 * \param [in] table_size  size of hash table
 * \return table index
 *********************************************************************** */
{
  return jenkins_hash(key) % table_size;
}

/* ********************************************************************* */
void InitializeHashTable(HashTable *hashTable, int nelement)
/*!
 * Allocates and initializes a hash table.
 *
 * The table size is fixed to `nelement` and all entries are marked
 * as empty. Key values are initialized to zero, which is treated
 * as an unused slot.
 *
 * \param [in,out] hashTable  pointer to hash table structure
 * \param [in]     nelement   number of entries to allocate
 *********************************************************************** */
{
  hashTable->table = (KeyValuePair *) malloc(nelement*sizeof(KeyValuePair));
  hashTable->table_size = nelement;
  int i;
  for (i=0; i<nelement; i++){
    hashTable->table[i].key = 0;
  }
  hashTable->key_min = INT_MIN;
  hashTable->key_max = INT_MAX;
}

/* ********************************************************************* */
void HashInsert(HashTable *hashTable, int key, int value)
/*!
 * Inserts a key-value pair into the hash table using linear probing.
 *
 * In case of collisions, the next available slot is searched
 * sequentially (circular probing).
 *
 * \param [in,out] hashTable  pointer to hash table
 * \param [in]     key        integer key (clump ID)
 * \param [in]     value      associated index/value
 *********************************************************************** */
{
  int index = HashFunction(key, hashTable->table_size);

  while (hashTable->table[index].key != 0) {
    index = (index + 1) % hashTable->table_size;
  }  

  hashTable->table[index].key = key;
  hashTable->table[index].value = value;
}

/* ********************************************************************* */
int HashSearch(HashTable *hashTable, int key)
/*!
 * Searches for a key in the hash table and returns its associated value.
 *
 * If the key is outside the stored key range or not found after full
 * probing, the function returns -1.
 *
 * Uses linear probing consistent with insertion strategy.
 *
 * \param [in] hashTable  pointer to hash table
 * \param [in] key        key to search
 * \return associated value or -1 if not found
 *********************************************************************** */
{
  if (key > hashTable->key_max || key < hashTable->key_min){
    return -1;
  }
  int index = HashFunction(key, hashTable->table_size);
  int attempts = 0;

  while (hashTable->table[index].key !=0 && attempts < hashTable->table_size){
    if (hashTable->table[index].key == key){
      return hashTable->table[index].value;
    }
    index = (index + 1) % hashTable->table_size;
    attempts++;
  }
  
  return -1;
}

/* ********************************************************************* */
void FreeHashTable(HashTable *hashTable)
/*!
 * Frees memory associated with the hash table.
 *
 * Only the internal table array is deallocated.
 *
 * \param [in,out] hashTable  pointer to hash table
 *********************************************************************** */
{
  free(hashTable->table);
}

