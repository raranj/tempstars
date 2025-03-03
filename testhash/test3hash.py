# import random
# import string
# import sys
# import hashlib
# import math
# import mmh3

# # define constants for our calculation
# KMER_LENGTH = 31
# BLOOM_SIZE = 2000

# def create_kmers(sequence, k):
#     return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]

# def load_sequence(file_path):
#     """Load the genomic sequence from a plain text file by joining all lines."""
#     with open(file_path, "r") as f:
#         sequence = "".join(line.strip() for line in f if line.strip())
#     return sequence

# def compute_jaccard_similarity(bf1, bf2):
#     bits1 = bf1.bitarray
#     bits2 = bf2.bitarray
#     intersection = (bits1 & bits2).count()
#     union = bits1.count() + bits2.count() - intersection
#     return intersection / union

# def get_k_min_hashes(dataset, method, k=50):
#     """Get the k smallest hash values from a dataset."""
#     hashes = [hash_element(item, method) for item in dataset]
#     return sorted(hashes)[:k]

# def compare_min_hashes(set1, set2):
#     """Compute Jaccard similarity based on k-min hash overlap."""
#     intersection = len(set(set1) & set(set2))
#     union = len(set(set1) | set(set2))
#     return intersection / union

# class BloomFilter:
#     """
#     A simple Bloom filter that uses a single hash function.
#     """
#     def __init__(self, size, hash_function):
#         self.size = size
#         self.hash_function = hash_function
#         self.bit_array = [False] * size

#     def add(self, item):
#         pos = self.hash_function(item) % self.size
#         self.bit_array[pos] = True

#     def check(self, item):
#         pos = self.hash_function(item) % self.size
#         return self.bit_array[pos]

# # MURMUR HASH
# def python_murmurhash(item):
#     return mmh3.hash(item, seed=0)

# # BUILT IN HASH
# def python_builtin_hash(item):
#     return hash(item.encode())

# # HASHLIB 
# def python_hashlib256(item):
#     return hashlib.sha256(item.encode()).hexdigest()

# def main():
#     # Map similarity percentage to filename.
#     file_map = {
#         "10": "genomic_data_10_similar.txt",
#         "20": "genomic_data_20_similar.txt",
#         "50": "genomic_data_50_similar.txt",
#         "100": "genomic_data_100_similar.txt"
#     }
    
#     # Dictionary of hash functions to test.
#     hash_functions = {
#         "murmurhash": python_murmurhash,
#         "sha256": python_hashlib256,
#         "builtin": python_builtin_hash
#     }
    
#     # Create a dictionary to store the Bloom filters for each hash function and each dataset.
#     bloom_filters = { hname: {} for hname in hash_functions }
    
#     for hname, hfunc in hash_functions.items():
#         print(f"Processing datasets using the {hname} hash function...")
#         for similarity, filepath in file_map.items():
#             bf = process_dataset_to_bloom_filter(filepath, hfunc)
#             bloom_filters[hname][similarity] = bf
    
#     # Use the 100% similar dataset as the reference and compare to the others for every hash method.
#     print("\nJaccard Similarity Results (compared to the 100% dataset):")
#     for hname in hash_functions:
#         bf_ref = bloom_filters[hname]["100"]
#         print(f"\nUsing {hname}:")
#         for sim in ["10", "20", "50", "100"]:
#             jaccard = compute_jaccard_similarity(bf_ref, bloom_filters[hname][sim])
#             print(f"  Dataset {sim}% similarity: Jaccard = {jaccard:.4f}")

# if __name__ == "__main__":
#     main()

import random
import string
import sys
import hashlib
import math
import mmh3

# Define constants for our calculations.
KMER_LENGTH = 31
BLOOM_SIZE = 2000000

def create_kmers(sequence, k):
    return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]

def load_sequence(file_path):
    """Load the genomic sequence from a plain text file by joining all non-empty lines."""
    with open(file_path, "r") as f:
        sequence = "".join(line.strip() for line in f if line.strip())
    return sequence

def compute_jaccard_similarity(bf1, bf2):
    # Use the bit_array attribute (note: not bf1.bitarray).
    bits1 = bf1.bit_array
    bits2 = bf2.bit_array
    intersection = sum(1 for b1, b2 in zip(bits1, bits2) if b1 and b2)
    union = sum(1 for b1, b2 in zip(bits1, bits2) if b1 or b2)
    return intersection / union if union != 0 else 0

def get_k_min_hashes(dataset, method, k=50):
    """Get the k smallest hash values from a dataset."""
    # Here we simply call the passed method for each item.
    hashes = [method(item) for item in dataset]
    return sorted(hashes)[:k]

def compare_min_hashes(set1, set2):
    """Compute Jaccard similarity based on k-min hash overlap."""
    intersection = len(set(set1) & set(set2))
    union = len(set(set1) | set(set2))
    return intersection / union if union != 0 else 0

class BloomFilter:
    """
    A simple Bloom filter that uses a single hash function.
    """
    def __init__(self, size, hash_function):
        self.size = size
        self.hash_function = hash_function
        self.bit_array = [False] * size

    def add(self, item):
        pos = self.hash_function(item) % self.size
        self.bit_array[pos] = True

    def check(self, item):
        pos = self.hash_function(item) % self.size
        return self.bit_array[pos]

# MURMUR HASH
def python_murmurhash(item):
    return mmh3.hash(item, seed=0)

# BUILT IN HASH
def python_builtin_hash(item):
    return hash(item.encode())

# HASHLIB 
def python_hashlib256(item):
    return int(hashlib.sha256(item.encode()).hexdigest(), 16)

def process_dataset_to_bloom_filter(filepath, hash_func, k=KMER_LENGTH, bf_size=BLOOM_SIZE):
    """
    Read the file, break the sequence into k-mers, create a Bloom filter using the given hash function, 
    and add each k-mer to the filter.
    """
    sequence = load_sequence(filepath)
    kmers = create_kmers(sequence, k)
    bf = BloomFilter(bf_size, hash_func)
    for kmer in kmers:
        bf.add(kmer)
    return bf

def main():
    # Map similarity percentage to filename.
    file_map = {
        "10": "genomic_data_10_similar.txt",
        "20": "genomic_data_20_similar.txt",
        "50": "genomic_data_50_similar.txt",
        "100": "genomic_data_100_similar.txt"
    }
    
    # Dictionary of hash functions to test.
    hash_functions = {
        "murmurhash": python_murmurhash,
        "sha256": python_hashlib256,
        "builtin": python_builtin_hash
    }
    
    # Create a dictionary to store the Bloom filters for each hash and dataset.
    bloom_filters = { hname: {} for hname in hash_functions }
    
    for hname, hfunc in hash_functions.items():
        print(f"Processing datasets using the {hname} hash function...")
        for similarity, filepath in file_map.items():
            bf = process_dataset_to_bloom_filter(filepath, hfunc)
            bloom_filters[hname][similarity] = bf
    
    # Use the 100% similar dataset as the reference and compare with all others.
    print("\nJaccard Similarity Results (compared to the 100% dataset):")
    for hname in hash_functions:
        bf_ref = bloom_filters[hname]["100"]
        print(f"\nUsing {hname}:")
        for sim in ["10", "20", "50", "100"]:
            jaccard = compute_jaccard_similarity(bf_ref, bloom_filters[hname][sim])
            print(f"  Dataset {sim}% similarity: Jaccard = {jaccard:.4f}")

if __name__ == "__main__":
    main()
