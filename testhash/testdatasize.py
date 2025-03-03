with open("genomic_data_100_similar.txt") as f:
    lines = f.readlines()
    
print(all(len(line.strip()) == 31 for line in lines))  # Should print True

def load_sequences(filename):
    with open(filename) as f:
        return set(line.strip() for line in f)

base = load_sequences("genomic_data_100_similar.txt")  # 100% similarity dataset
test = load_sequences("genomic_data_100_similar.txt")   # 10% similarity dataset

overlap = len(base & test) / len(base)
print(f"Observed Similarity: {overlap * 100:.2f}%")  # Should be around 10%