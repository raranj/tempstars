#CURRENT APPROACH 
# creates Bloom filters for sequences from input dataset files (command argument)
# supposed to allow for faster testing 

import random
import string
import sys
import mmh3
#define constants for our calculation
KMER_LENGTH = 25
BLOOM_SIZE = 2000000
NUM_HASH_FUNC = 1


def create_kmers(sequence, k):
    return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]


class BloomFilter:
    def __init__(self, size=BLOOM_SIZE):
        self.size = size
        self.bit_array = [False] * size  # Initialize all bits to False

    def _hashes(self, item):
        #get two independent hash values using different seeds
        hash1 = mmh3.hash(item, seed=0) % self.size
        hash2 = mmh3.hash(item, seed=15) % self.size
        return hash1, hash2

    def add(self, item):
        """Add an item to the Bloom filter using two hash functions."""
        hash1, hash2 = self._hashes(item)
        self.bit_array[hash1] = True
        self.bit_array[hash2] = True

    def check(self, item):
        """Check if an item may exist in the Bloom filter."""
        hash1, hash2 = self._hashes(item)
        return self.bit_array[hash1] and self.bit_array[hash2]


def process_dataset_to_bloom_filter(fastq, k=KMER_LENGTH, bf_size=BLOOM_SIZE, num_hashes=NUM_HASH_FUNC):
    #create bloom filter
    bf = BloomFilter(size=bf_size)
    previous_bases = ""

    with open(fastq, "r") as fq: 
      line_num = 0
      valid_count = 0 
      for line in fq:
        # if (line_num > 1000): # remove line when you need to run whole file
        #   break
        if line_num % 4 == 1: # gets specific line of fastq that is the actual sequence 
          line = line.strip()
          if 'N' not in line: 
            # add characters from previous line to this line so we can get overlapping reads 
            if previous_bases:
              line = previous_bases + line

            kmers = create_kmers(line, k)

            #add each kmer we get into bloom filter
            for kmer in kmers:
              bf.add(kmer)


            previous_bases = line[-(k-1):]
            print(valid_count)
          
          valid_count += 1

        line_num += 1


    print(f"Processed {fastq} --> Bloom filter with {k}-mers created.")
    return bf

def test_false_positive_rate(bf, num_inserted=45635, num_test=500000):
 
    inserted_items = set()
    while len(inserted_items) < num_inserted:
        inserted_items.add("".join(random.choices(string.ascii_uppercase, k=4)))

    for item in inserted_items:
        bf.add(item)

    not_included_items = set()
    while len(not_included_items) < num_test:
        new_item = "".join(random.choices(string.ascii_uppercase, k=4))
        if new_item not in inserted_items: 
            not_included_items.add(new_item)

    false_positives = sum(bf.check(item) for item in not_included_items)
    fpr = (false_positives / num_test) * 100  

    print(f"False Positives: {false_positives} out of {num_test} ({fpr:.4f}% FPR)")
    
    return fpr


if __name__ == "__main__":
  if len(sys.argv) < 3:
      print("Usage: python file.py <fastq> <output_textfile> ...")
      sys.exit(1)

  #place command arguments into variables 
  dataset = sys.argv[1]
  output_file = sys.argv[2]

  # creates one bloom filter for a specified input dataset
  bloom_filter = process_dataset_to_bloom_filter(dataset)

  #writing the contents of the bloom filter to our output file 
  with open(output_file, "w") as file:
    file.write("".join(["1" if bit else "0" for bit in bloom_filter.bit_array]))  # Convert bit array to string


  print("Data set has been converted into bloom filter --> ", output_file)