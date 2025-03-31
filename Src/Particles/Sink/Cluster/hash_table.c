#include "pluto.h"

/* Hash Table Implementation for quick search of the index of a given acc value*/

uint32_t jenkins_hash(uint32_t key) {
    key = (key + 0x7ed55d16) + (key << 12);
    key = (key ^ 0xc761c23c) ^ (key >> 19);
    key = (key + 0x165667b1) + (key << 5);
    key = (key + 0xd3a2646c) ^ (key << 9);
    key = (key + 0xfd7046c5) + (key << 3);
    key = (key ^ 0xb55a4f09) ^ (key >> 16);
    return key;
}

int HashFunction(int key, int table_size)
{
  return jenkins_hash(key) % table_size;
}

void InitializeHashTable(HashTable *hashTable, int nelement)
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


void HashInsert(HashTable *hashTable, int key, int value)
{
  int index = HashFunction(key, hashTable->table_size);

  while (hashTable->table[index].key != 0) {
    index = (index + 1) % hashTable->table_size;
  }  

  hashTable->table[index].key = key;
  hashTable->table[index].value = value;
}

int HashSearch(HashTable *hashTable, int key)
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

void FreeHashTable(HashTable *hashTable)
{
  free(hashTable->table);
}

