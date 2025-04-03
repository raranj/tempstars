import mmh3
import heapq
import math

KMER_SIZE = 22
def get_kmers(sequence, k):
    return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]

def normalize_hash(kmer, seed=1):
  # need to get unsigned bit and then divide by 2^64 to get a floating point between 0 and 1 so that we can do  distribution
    h = mmh3.hash64(kmer, seed=seed)[0] & 0xFFFFFFFFFFFFFFFF 
    return h / 2**64 

def estimate_cardinality(file_path, k=KMER_SIZE, minhash_k=1500, seed=1):
    #minimum values -- k smallest hashes
    hash_heap = [] 

    with open(file_path, 'r') as f:
      sequence = ''
      line_count = 0
      for line in f:
        line_count +=1
        if line_count % 5000000 == 0: 
          print(line_count)
        if line.startswith('>'):  # FASTA header
            if sequence:
                #make sequence uppercase adn get all kmers
                for kmer in get_kmers(sequence.upper(), k):
                    val = normalize_hash(kmer, seed)
                    #if heap has fewer than minhash_k values we just add it
                    if len(hash_heap) < minhash_k:
                        #push -val so that it goes in opposite direction
                        heapq.heappush(hash_heap, -val)
                    else:
                        #then if val is less than the current maximum value (negated at front of list)
                        if val < -hash_heap[0]:
                            #remove it and push new one
                            heapq.heappop(hash_heap)
                            heapq.heappush(hash_heap, -val)
                sequence = ''
        else:
            sequence += line.strip()

      # Process last sequence
      if sequence:
          for kmer in get_kmers(sequence.upper(), k):
              val = normalize_hash(kmer, seed)
              if len(hash_heap) < minhash_k:
                  heapq.heappush(hash_heap, -val)
              else:
                  if val < -hash_heap[0]:
                      heapq.heappop(hash_heap)
                      heapq.heappush(hash_heap, -val)

    #take max and negate it, becomes min
    v_k = -max(hash_heap)
    estimated_unique_kmers = (minhash_k - 1) / v_k
    return estimated_unique_kmers

def optimal_bloom_filter_size(n, p):
    m = - (n * math.log(p)) / (math.log(2) ** 2)
    k = (m / n) * math.log(2)
    return int(m), int(k)

fasta_file = "data/SRR3405448.fasta"  
kmer_size = KMER_SIZE
minhash_k = 1500
target_false_positive_rate = 0.05
seed = 1

estimated_n = estimate_cardinality(fasta_file, kmer_size, minhash_k, seed)
print("Estimated unique ", kmer_size, "-mers: " estimated_n)

bloom_size_bits, num_hashes = optimal_bloom_filter_size(estimated_n, target_false_positive_rate)
print("Recommended Bloom filter size: ", bloom_size_bits, "bits")
