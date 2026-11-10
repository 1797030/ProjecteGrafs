# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx
import matplotlib.pyplot as plt


# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #


# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def feature_list(genome: SeqRecord, query: str) -> list:
    '''
    Extract CDS features with specific feature description.
    - param genome : SeqRecord
        genome SeqRecord object to be analyzed.
    - param query : str
        feature descriptor.
    - return list
        list of tuples (locus_tag, protein_id) matching descriptor.
    '''

    ret_list = []
    for feat in genome.features:
        if feat.type == 'CDS':
            if query in feat.qualifiers['product'][0]:
                if 'protein_id' in feat.qualifiers.keys():
                    ret_list.append((feat.qualifiers['locus_tag'], feat.qualifiers['protein_id']))
    return ret_list


def gene_qualifier(query: str, query_field: str,
                   target_field: str, genome: SeqRecord) -> tuple:
    '''
    Obtain the specified qualifier identifier for a given gene qualifier
    - param: query: str
        gene name/locus_tag to map to corresponding locus_tag/name
    - param: query_field: str
        query type indicator (gene/locus_tag/protein_id/product)
    - param: target_field: str
        target type indicator (gene/locus_tag/protein_id/product)
    - param: genome : SeqRecord
        genome SeqRecord object containing features
    - return: tuple
        int : feature index
        str : specified qualifier for gene (empty string if no match)
    '''

    feat_num = 0
    ret_value = ''
    max_features = len(genome.features)
    while ret_value == '' and feat_num < max_features:
        if genome.features[feat_num].type == 'gene':
            if genome.features[feat_num].qualifiers[query_field][0] == query:
                ret_value = genome.features[feat_num].qualifiers[target_field][0]
            else:
                feat_num = feat_num + 1
        else:
            feat_num = feat_num + 1
    return feat_num, ret_value

def TF_RISet_parse(tf_riset_filename: str, tf_set_filename: str, \
                   detect_operons: bool, max_intergenic_dist: int, \
                   genome: SeqRecord) -> nx.DiGraph:
    """
    Parse TF-RISet file to obtain a TRN graph.
    The TFSet file will be used to extract information on the gene coding for
    each transcription factor [4)geneCodingForTF, 5)geneBnumberCodingForTF]
    The TF-RISet file will be used to extract genes regulated by each TF.
    We will create nodes using their locus_tag identifier, and save the gene
    name as a 'name' attribute.
    If selected, operons will be predicted for each of these genes to determine
    the entire set of genes regulated by the TF.

    - param: tf_riset_filename : str
        name/path of the TF_RISet file
    - param: tf_set_filename : str
        name/path of the TFSet file
    - param: detect_operons : bool
        whether we run operon detection
    - param: max_intergenic_dist : int
        maximum distance between consecutive, same strand genes
    - param: genome : SeqRecord
        genome SeqRecord object to extract information from
    - return: TF dictionary
    """

    G = nx.DiGraph()
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    # Diccionario:
    # nombre del TF -> (nombre del gen, locus_tag)
    tf_dict = {}

    with open(tf_set_filename, "r", encoding="utf-8", newline="") as file:
        reader = csv.DictReader(file, delimiter="\t")

        for row in reader:
            tf_name = row["2)tfName"].strip()
            gene_name = row["4)geneCodingForTF"].strip()
            locus_tag = row["5)geneBnumberCodingForTF"].strip()

            tf_dict[tf_name] = (gene_name, locus_tag)

    # Leer las interacciones regulatorias
    with open(tf_riset_filename, "r", encoding="utf-8", newline="") as file:
        reader = csv.DictReader(file, delimiter="\t")

        for row in reader:
            regulator_name = row["4)regulatorName"].strip()
            target_name = row["17)firstGene"].strip()

            # Comprobar que el TF existe en TFSet
            if regulator_name not in tf_dict:
                continue

            tf_gene_name, tf_locus = tf_dict[regulator_name]

            # Buscar el locus_tag del gen regulado en el GenBank
            _, target_locus = gene_qualifier(
                target_name,
                "gene",
                "locus_tag",
                genome
            )

            # Si no se encuentra el gen, se ignora la interacción
            if target_locus == "":
                continue

            # Añadir el nodo del factor de transcripción
            if tf_locus not in G:
                G.add_node(
                    tf_locus,
                    ntype="TF",
                    name=tf_gene_name
                )

            # Añadir el nodo del gen regulado
            if target_locus not in G:
                G.add_node(
                    target_locus,
                    ntype="TG",
                    name=target_name
                )
            else:
                # Si ya era TF, no cambiarlo a TG
                if G.nodes[target_locus]["ntype"] != "TF":
                    G.nodes[target_locus]["ntype"] = "TG"

            # Crear la arista dirigida TF -> gen regulado
            G.add_edge(tf_locus, target_locus)

    # ----------------- END OF FUNCTION --------------------- #

    return G


if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #

    import time
    start_time = time.time()

    # read in genome file as SeqRecord object
    genome = SeqIO.read("U00096.3.gb", "genbank")

    # parse TF_RISet file to obtain networks
    G1 = TF_RISet_parse('TF-RISet.tsv', 'TFSet.tsv', False, 0, genome)

    # report basic network stats
    print("Nombre de nodes", G1.number_of_nodes())
    print("Nombre d'arestes", G1.number_of_edges())
    pos = nx.spring_layout(G1, k=0.15, iterations=50)
    nx.draw(
    G1, 
    pos,
    with_labels=False,         # APAGAR las etiquetas es lo que más limpiará el grafo
    node_size=20,              # Hacer los nodos mucho más pequeños (ej. 20 o 50)
    node_color='pink',      
    edge_color='gray',
    width=0.5,                 # Aristas más finas
    alpha=0.6                  # Transparencia para que las superposiciones se vean menos densas
    )
    plt.show()
    

    # export graph
    nx.write_graphml(G1, 'Ecoli_TRN.graphml')

    print("--- %s seconds ---" % (time.time() - start_time))

    # ------------------- END OF MAIN ------------------------ #
