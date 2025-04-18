import numpy as np

# --------- CONFIG ---------
FILTERS = {
    "Tumor": "bloom_filters_for_use/kidney_tumor_SRR3405453_bloom.txt",
    "Normal": "bloom_filters_for_use/kidney_normal_SRR3405450_bloom.txt",
    "Unknown1": "bloom_filters_for_use/intestine_colon_tumor_SRR3405459_bloom.txt",  # tumor
    "Unknown2": "bloom_filters_for_use/intestine_colon_normal_SRR3405458_bloom.txt" ## normal 
}
# --------------------------

def load_bloom_filter(path):
    with open(path, 'r') as f:
        bits = f.read().strip()
    return np.array([int(b) for b in bits], dtype=bool)

def jaccard_similarity(bf1, bf2):
    intersection = np.logical_and(bf1, bf2).sum()
    union = np.logical_or(bf1, bf2).sum()
    return intersection / union if union > 0 else 0.0

def classify_by_jaccard(test_bf, tumor_bf, normal_bf):
    jacc_tumor = jaccard_similarity(test_bf, tumor_bf)
    jacc_normal = jaccard_similarity(test_bf, normal_bf)
    
    label = "CANCEROUS" if jacc_tumor > jacc_normal else "NORMAL"
    return label, jacc_tumor, jacc_normal

def main():
    print("Loading all Bloom filters...")
    bloom_filters = {name: load_bloom_filter(path) for name, path in FILTERS.items()}
    
    tumor_bf = bloom_filters["Tumor"]
    normal_bf = bloom_filters["Normal"]

    print("\n=== CLASSIFICATION RESULTS ===")
    for name, test_bf in bloom_filters.items():
        if name in ["Tumor", "Normal"]:
            continue  # Skip ground truth filters
        label, jacc_tumor, jacc_normal = classify_by_jaccard(test_bf, tumor_bf, normal_bf)
        print(f"\n{name}:")
        print(f"  Jaccard w/ Tumor:  {jacc_tumor:.4f}")
        print(f"  Jaccard w/ Normal: {jacc_normal:.4f}")
        print(f"  ➤ Classified as: {label}")

if __name__ == "__main__":
    main()
