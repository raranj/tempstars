#CURRENT APPROACH 
# creates Bloom filters for sequences from input dataset files (command argument)
# supposed to allow for faster testing 
import mmh3
import random
import string
import sys

#define constants for our calculation
KMER_LENGTH = 25
BLOOM_SIZE = 2000000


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

def process_dataset_to_bloom_filter(fasta_file, k=KMER_LENGTH, bf_size=BLOOM_SIZE):
    #create bloom filter
    bf = BloomFilter(size=bf_size)
    sequence = ""

    with open(fasta_file, "r") as fasta: 
      line_num = 0
      valid_count = 0 

      for line in fasta:
        # print(line_num)
        # if (line_num > 394): # remove line when you need to run whole file
        #   break

        line = line.strip()
        if line.startswith(">"): # gets specific line of fasta that is the actual sequence 
          if sequence:
            # print("hit sequence")
            kmers = create_kmers(sequence, k)

            print("length of sequence ", len(sequence))
            print("length of kmers  ", len(kmers))
            for kmer in kmers:
              bf.add(kmer)
            
          sequence = ""

        else:
          if 'N' not in line:  # Skip sequences with 'N'
            sequence += line  # Append valid sequence lines
            valid_count += 1

        line_num += 1

    # Process last sequence after loop ends
    if sequence:
        kmers = create_kmers(sequence, k)
        print("length of sequence ", len(sequence))
        print("length of kmers  ", len(kmers))
        for kmer in kmers:
          bf.add(kmer)

    print(f"Processed {fasta_file} --> Bloom filter with {k}-mers created.")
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
      print("Usage: python file.py <fasta> <output_textfile> ...")
      sys.exit(1)

  #place command arguments into variables 
  fasta = sys.argv[1]
  output_file = sys.argv[2]

  # creates one bloom filter for a specified input dataset
  bloom_filter = process_dataset_to_bloom_filter(fasta)

  #writing the contents of the bloom filter to our output file 
  with open(output_file, "w") as file:
    file.write("".join(["1" if bit else "0" for bit in bloom_filter.bit_array]))  # Convert bit array to string


  print("Data set has been converted into bloom filter --> ", output_file)



  result1 = bloom_filter.check("CATTAAATGGAATGAGGTCTCTTAG")
  result2 = bloom_filter.check("GGAATGAGGTCTCTTAGTACAGTTA")
  result3 = bloom_filter.check("CTGAAATTAAATTACTTCAACTAAA")
  result4 = bloom_filter.check("CTATCACAGGACCCAGAGCCTATGC")
  result5 = bloom_filter.check("CAT")
  