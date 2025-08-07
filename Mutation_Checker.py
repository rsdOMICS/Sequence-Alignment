# Check Mutations
from Bio import pairwise2
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
def align(s, t): # Using two different alignment methods with different parameters
    u = Seq(s)
    v = Seq(t)
    Alignment1 = pairwise2.align.globalxx(u, v)
    Alignment2 = pairwise2.align.globalms(u, v, 2, -1, -2, -0.5)
    Alignment3 = pairwise2.align.globalms(u, v, 1, -1, -1, -1)

    # Selecting the best alignment method
    Best_score = 0
    Best_method = None
    methods = [Alignment1, Alignment2, Alignment3]
    for Alignments in methods:
        al = Alignments[0]
        Score = al.score
        if Score > Best_score:
            Best_score = Score
            Best_method = al 
    Wild_Type_Alignment = Best_method.seqA
    Target_Alignment = Best_method.seqB

    print("=== ALIGNMENT RESULTS ===")
    print(f"Alignment score: {Best_score}")
    print(f"Sequence 1 length: {len(Wild_Type_Alignment)}")
    print(f"Sequence 2 length: {len(Target_Alignment)}")
    print()

    # Checking for Similarities, Mutations, Insertions, and Deletions
    mutations = 0
    insertions = 0
    deletions = 0
    similarity = 0
    differences = []
    mut = []
    dele = []
    insert = []

    for i, (a, b) in enumerate(zip(Wild_Type_Alignment, Target_Alignment)):
        if a != b:
            if b == '-':
                deletions += 1
                dele.append({"position": i, "Reference": a, "Target": b})
            elif a == '-':
                insertions += 1    
                insert.append({a:b})
            else:
                mutations += 1
                mut.append({"position": i, "Reference":a, "Target":b})
            differences.append({"position": i, "Reference": a, "Target": b})
        elif a == '-':
            insertions += 1
            differences.append({"position": i, "Reference": a, "Target": b})
        elif a == b:
            similarity += 1
    
    print("Similarities: " + str(similarity))
    print()
    print(f"Insertions: "+ str(insertions))
    print(insert)
    print()
    print(f"Deletions: "+ str(deletions))
    print(dele)
    print()
    print("Mutations: " + str(mutations))
    print(mut)

# Input your sequences
s = "MMKRNILAVVIPALLVAGAANAAEIYNKNGNKLDFYGKMVGEHVWTTNGDTSSDDTTYARIGLKGETQINDQLIGYGQWEYNMDASNVEGSQTTKTRLAFAGLKAGEYGSFDYGRNYGAIYDVEAATDMLVEWGGDGWNYTDNYMTGRTNGVATYRNSDFFGLVDGLSFALQYQGKNDHDRAIRKQNGDGFSTAATYAFDNGIALSAGYSSSNRSVDQKADGNGDKAEAWATSAKYDANNIYAAVMYSQTYNMTPEEDNHFAGKTQNFEAVVQYQFDFGLRPSIGYVQTKGKDLQSRAGFSGGDADLVKYIEVGTWYYFNKNMNVYAAYKFNQLDDNDYTKAAGVATDDQAAVGIVYQF"
t = "MMKRNILAVVIPALLVAGAANAAEIYNKNGNKLDFYGKMVGEHVWTTNGDTSSDDTTYARIGLKGETQINDQLIGYGQWEYNMDASNVEGSQTTKTRLAFAGLKAGEYGSFDYGRNYGAIYDVEAATDMLVEWGGDGWNYTDNYMTGRTNGVATYRNSDFFGLVDGLSFALQYQGKNDHDRAIRKQNGDGFSTAATYAFDNGIALSAGYSSSNRSVDQKADGNGDKAEAWATSAKYDANNIYAAVMYSQTYNMTPEEDNHFAGKTQNFEAVVQYHLDSTSVLQKA"
align(s, t)    