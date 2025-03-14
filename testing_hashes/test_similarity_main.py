import numpy as np
import mmh3
import hashlib
import random
import pandas as pd
from bitarray import bitarray

#kmers per dataset, similiarity constants to test, bloom filter size, number of hashes
NUM_KMERS = 500  
SIMILARITY_LEVELS = [10, 20, 30, 40, 50, 60, 70, 80, 90, 100]  
BLOOM_FILTER_SIZE = 2000 
NUM_HASHES = 1  
MINHASH_K = 100  # number of smallest hash values to track for minhash

#& 0xFFFFFFFF  to limit to 32 bits

def hash_builtin(value):
    return hash(value) & 0xFFFFFFFF  

def hash_murmur(value):
    return mmh3.hash(value) & 0xFFFFFFFF

def hash_sha256(value):
    return int(hashlib.sha256(value.encode()).hexdigest(), 16) & 0xFFFFFFFF

#dictionary holds the hash functions we test
HASH_FUNCTIONS = {
    "builtin": hash_builtin,
    "murmur": hash_murmur,
    "sha256": hash_sha256
}

class BloomFilter:
    def __init__(self, size, num_hashes, hash_func):
        self.size = size
        self.num_hashes = num_hashes
        self.hash_func = hash_func
        self.bit_array = bitarray(size)
        self.bit_array.setall(0)
    
    def add(self, item):
        for i in range(self.num_hashes):
            index = (self.hash_func(item + str(i)) % self.size)
            self.bit_array[index] = 1 #set true
    #return num bits set to 1
    def count_ones(self):
        return self.bit_array.count()
    #get the jaccard between two filters 
    def jaccard_similarity(self, other):
        intersection = (self.bit_array & other.bit_array).count()
        union = (self.bit_array | other.bit_array).count()
        if (union > 0):
          return intersection / union
        return 0

#create specified num of kmers for specified length 
def generate_kmers(num_kmers, length=10):
    return ["".join(random.choices("ACGT", k=length)) for i in range(num_kmers)]

#modify given base so that it is __% similar to the base
def modify_dataset(base_kmers, similarity, num_kmers):
    num_common = int(num_kmers * (similarity / 100))
    common_kmers = random.sample(base_kmers, num_common)
    new_kmers = common_kmers + generate_kmers(num_kmers - num_common)
    random.shuffle(new_kmers)
    return new_kmers

def compute_minhash(kmers, hash_func, minhash_k=100):
    hashes = sorted(hash_func(kmer) for kmer in kmers)  #sort the hash values
    return set(hashes[:minhash_k])  #get the k smallest hash values

def compute_similarity(base_kmers, dataset, hash_name, hash_func, bloom_filter_size, num_hashes, minhash_k):
  #similiarity by jaccard and minhash jaccard
    bf_base = BloomFilter(bloom_filter_size, num_hashes, hash_func)
    bf_dataset = BloomFilter(bloom_filter_size, num_hashes, hash_func)

    for kmer in base_kmers:
        bf_base.add(kmer)
    for kmer in dataset:
        bf_dataset.add(kmer)

    bloom_jaccard = bf_base.jaccard_similarity(bf_dataset)

    minhash_base = compute_minhash(base_kmers, hash_func, minhash_k)
    minhash_dataset = compute_minhash(dataset, hash_func, minhash_k)
    if (len(minhash_base | minhash_dataset) > 0): 
      minhash_jaccard = len(minhash_base & minhash_dataset) / len(minhash_base | minhash_dataset)
    else:
       minhash_jaccard = 0

    return {
        "Hash Function": hash_name,
        "Bloom Jaccard": bloom_jaccard,
        "MinHash Jaccard": minhash_jaccard
    }

def run_test(output_file="experiment_results.txt"):
    base_kmers = generate_kmers(NUM_KMERS)

    results = []

    for similarity in SIMILARITY_LEVELS:
        dataset = modify_dataset(base_kmers, similarity, NUM_KMERS)
        
        for hash_name, hash_func in HASH_FUNCTIONS.items():
            result = compute_similarity(base_kmers, dataset, hash_name, hash_func, BLOOM_FILTER_SIZE, NUM_HASHES, MINHASH_K)
            result["Similarity %"] = similarity
            results.append(result)

    #pandas dataframe
    results_df = pd.DataFrame(results)
    print(results_df)

    results_df.to_csv(output_file, sep="\t", index=False)
    print(f"Results written to {output_file}")


if __name__ == "__main__":
    import os
    import sys
    if len(sys.argv) > 1:
        output_filename = sys.argv[1]
    else:
        output_filename = "experiment_results.txt"
    run_test(output_filename)

