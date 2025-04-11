#CURRENT APPROACH 
# creates Bloom filters for sequences from input dataset files (command argument)
# supposed to allow for faster testing 
import mmh3
import random
import string
import sys

#define constants for our calculation
KMER_LENGTH = 22
BLOOM_SIZE = 200_000_000
FIRST_PASS_SIZE = 400_000_000


def create_kmers(sequence, k):
    return [sequence[i:i+k] for i in range(len(sequence) - k + 1)]


class BloomFilter:
    def __init__(self, size=BLOOM_SIZE):
        self.size = size
        self.bit_array = [False] * size  # Initialize all bits to False

    def _hash(self, item):
      return mmh3.hash(item, seed=1) % self.size
    def add(self, item):
      """Add an item to the Bloom filter using a single hash."""
      index = self._hash(item)
      self.bit_array[index] = True

    def check(self, item):
      """Check if an item may exist in the Bloom filter."""
      index = self._hash(item)
      return self.bit_array[index]

def process_dataset_to_bloom_filter_remove_single(fasta_file, k=KMER_LENGTH,
                                         first_pass_size=FIRST_PASS_SIZE,
                                         final_bf_size=BLOOM_SIZE):
    first_pass_bf = BloomFilter(size=first_pass_size)

    final_bf = BloomFilter(size=final_bf_size)

    sequence = ""
    line_num = 0
    valid_count = 0

    with open(fasta_file, "r") as fasta:
        for line in fasta:
            line = line.strip()
            line_num += 1
            if line_num % 1_000_000 == 0:
                print(f"Processing line: {line_num}")

            if line.startswith(">"):
                if sequence:
                    kmers = create_kmers(sequence.upper(), k)
                    for kmer in kmers:
                        if first_pass_bf.check(kmer):
                            final_bf.add(kmer)
                        first_pass_bf.add(kmer)
                    sequence = ""
            else:
                if 'N' not in line:
                    sequence += line
                    valid_count += 1

    # Handle last sequence
    if sequence:
        kmers = create_kmers(sequence.upper(), k)
        for kmer in kmers:
            if first_pass_bf.check(kmer):
                final_bf.add(kmer)
            first_pass_bf.add(kmer)

    print(f"Finished processing {fasta_file}")
    return final_bf



if __name__ == "__main__":
  if len(sys.argv) < 3:
      print("Usage: python file.py <fasta> <output_textfile> ...")
      sys.exit(1)

  #place command arguments into variables 
  fasta = sys.argv[1]
  output_file = sys.argv[2]

  # creates one bloom filter for a specified input dataset
  bloom_filter = process_dataset_to_bloom_filter_remove_single(fasta)

  #writing the contents of the bloom filter to our output file 
  with open(output_file, "w") as file:
    file.write("".join(["1" if bit else "0" for bit in bloom_filter.bit_array]))  # Convert bit array to string

  print("Data set has been converted into bloom filter --> ", output_file)
