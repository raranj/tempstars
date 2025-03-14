import sys

def load_bloom_filter(input_file_path):
    with open(input_file_path, "r") as f:
        #load the bloom filter from a text file into a bit array
        bit_array = [int(bit) for bit in f.read().strip()]
    return bit_array

def compute_jaccard_similarity(bf1, bf2):
  #computes jaccard similarity between two bloom filters that are as bit arrays
    intersection = sum(b1 & b2 for b1, b2 in zip(bf1, bf2)) #<--- zip function goes over two arrays at once
    union = sum(b1 | b2 for b1, b2 in zip(bf1, bf2))
    if union > 0: 
      return intersection

    return 0

def classify_sequence(test_bf, cancer_bf, normal_bf):
    similarity_to_cancer = compute_jaccard_similarity(test_bf, cancer_bf)
    similarity_to_normal = compute_jaccard_similarity(test_bf, normal_bf)

    print(f"\nSimilarity to Cancer Tissue: {similarity_to_cancer:.4f}")
    print(f"Similarity to Normal Tissue: {similarity_to_normal:.4f}")

    if similarity_to_cancer > similarity_to_normal: 
      classification = "Cancer"
    else: 
      classification = "Normal"

    print(f"Classification: {classification}")
    return classification

def classify_using_genes(test_bf, cancer_gene_filters, normal_gene_filters):
    similarities = {}  # similarities for cancer genes
    normal_similarities = {}  # similarities for normal genes

    # get similarity for cancer genes
    for gene, (gene_bf, threshold) in cancer_gene_filters.items():
        similarity = compute_jaccard_similarity(test_bf, gene_bf)
        similarities[gene] = similarity

    # compute similarity for normal genes
    for gene, (gene_bf, threshold) in normal_gene_filters.items():
        similarity = compute_jaccard_similarity(test_bf, gene_bf)
        normal_similarities[gene] = similarity

    passed_genes = []
    for gene, similarity in similarities.items():
        threshold = cancer_gene_filters[gene][1]  
        if similarity >= threshold:
            passed_genes.append(gene)  

    # check if too similar to normal genes
    too_normal = False
    for gene, similarity in normal_similarities.items():
        threshold = normal_gene_filters[gene][1]  
        if similarity > threshold:
            too_normal = True  
            break  


    #  classification Decision
    if too_normal:
        return "Normal"
    elif len(passed_genes) >= len(cancer_gene_filters) / 2:
        return "Cancer"
    else:
        return "Normal"


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print("Usage: python classify.py <test_bloom> <cancer_bloom> <normal_bloom>")
        sys.exit(1)

    test_bloom_file = sys.argv[1]      
    cancer_bloom_file = sys.argv[2]    
    normal_bloom_file = sys.argv[3]    

    test_bf = load_bloom_filter(test_bloom_file)
    cancer_bf = load_bloom_filter(cancer_bloom_file)
    normal_bf = load_bloom_filter(normal_bloom_file)

    classification = classify_sequence(test_bf, cancer_bf, normal_bf)

    cancer_associated_genes = {
        "BRCA1": (load_bloom_filter("output_blooms_with_murmur/bloom_BRCA1.txt"), 0.0), # must define the thresholds
        "BRCA2": (load_bloom_filter("output_blooms_with_murmur/bloom_BRCA2.txt"), 0.0), # must define the thresholds
        "EGFR": (load_bloom_filter("output_blooms_with_murmur/bloom_EGFR.txt"), 0.0), # must define the thresholds
        "KRAS": (load_bloom_filter("output_blooms_with_murmur/bloom_kras.txt"), 0.0), # must define the thresholds
        "MLH1": (load_bloom_filter("output_blooms_with_murmur/bloom_MLH1.txt"), 0.0), # must define the thresholds
        "MYC": (load_bloom_filter("output_blooms_with_murmur/bloom_MYC"), 0.0), # must define the thresholds
        "TP53": (load_bloom_filter("output_blooms_with_murmur/bloom_TP53.txt"), 0.0), # must define the thresholds
    }
    normal_associated_genes = {
        # must input normal genes
    }

    classify_using_genes(test_bf, cancer_associated_genes, normal_associated_genes)

