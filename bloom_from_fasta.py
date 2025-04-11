import mmh3
import random
import string
import sys

# Define constants for our calculation
KMER_LENGTH = 20
BLOOM_SIZE = 200_000_000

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

def process_dataset_to_bloom_filter(fasta_file, k=KMER_LENGTH, bf_size=BLOOM_SIZE):
    # Create bloom filter
    bf = BloomFilter(size=bf_size)
    sequence = ""

    with open(fasta_file, "r") as fasta: 
        line_num = 0
        valid_count = 0 

        for line in fasta:
            if line_num % 10_000_000 == 0:
                print(f"Processing line: {line_num}")

            line = line.strip()
            if line.startswith(">"):  # Header line
                if sequence:
                    kmers = create_kmers(sequence, k)
                    for kmer in kmers:
                        bf.add(kmer)
                sequence = ""
            else:
                if 'N' not in line:  # Skip ambiguous bases
                    sequence += line
                    valid_count += 1
            line_num += 1

        # Final sequence
        if sequence:
            kmers = create_kmers(sequence, k)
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

def count_bits_from_file(filename):
    count_0 = 0
    count_1 = 0

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()
            count_0 += line.count('0')
            count_1 += line.count('1')

    total = count_0 + count_1
    print(f"Total 0s: {count_0}")
    print(f"Total 1s: {count_1}")
    print(f"Percentage 1s: {count_1 / total:.4f}")
    print(f"Percentage 0s: {count_0 / total:.4f}")

if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python file.py <fasta> <output_textfile>")
        sys.exit(1)

    fasta = sys.argv[1]
    output_file = sys.argv[2]

    bloom_filter = process_dataset_to_bloom_filter(fasta)

    with open(output_file, "w") as file:
        file.write("".join(["1" if bit else "0" for bit in bloom_filter.bit_array]))

    print("Data set has been converted into bloom filter -->", output_file)

    count_bits_from_file(output_file)
