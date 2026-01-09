from tqdm import tqdm
import networkx as nx
import pandas as pd
from scipy.stats import hypergeom
from math import sqrt
import numpy as np
import random
import os
import argparse

parser = argparse.ArgumentParser(description="scGPSnet DiseaseModule Module Generation")
parser.add_argument(
    "--genePath",
    type=str,
    required=True,
    help="Path to the input gene signature file (Gene Weight)",
)
parser.add_argument(
    "--ppiPath",
    type=str,
    required=True,
    help="Path to the cell type specifical human interactome edge list file",
)
parser.add_argument(
    "--nExper", type=int, required=True, help="Number of experiments to run"
)
args = parser.parse_args()

InputGeneSignature_Path = args.genePath
HumanInteractome_edgeList_Path = args.ppiPath
N_EXPER = args.nExper

def InteractomePreProcess(remove_selfLoop):
    HumanInteractome_edgeList = pd.read_csv(HumanInteractome_edgeList_Path)

    PPI_nxG = nx.from_pandas_edgelist(
        df=HumanInteractome_edgeList, source="#Protein A", target="Protein B"
    )

    if remove_selfLoop:
        PPI_nxG.remove_edges_from(nx.selfloop_edges(PPI_nxG))

    NODE_NEIGHBOR = dict(PPI_nxG.adjacency())
    NODE_NEIGHBOR = {k: set(v.keys()) for k, v in NODE_NEIGHBOR.items()}

    return (PPI_nxG, NODE_NEIGHBOR)


PPI_nxG, NODE_NEIGHBOR = InteractomePreProcess(remove_selfLoop=True)


def InputGenePreProcess(InputGeneSignature_Path, PCT_SCORE=1, Scale_Score=1):
    InputGeneSignature = pd.read_csv(InputGeneSignature_Path)
    InputGeneSignature = InputGeneSignature.loc[:, ["SYMBOL", "ENTREZID", "Frequency"]]

    InputGeneSignature = InputGeneSignature.nlargest(
        n=int(PCT_SCORE * InputGeneSignature.shape[0]), columns="Frequency"
    )

    InputGeneSignature_subset = InputGeneSignature[
        InputGeneSignature["ENTREZID"].isin(NODE_NEIGHBOR)
    ]

    ID2POS = {entrez: index for index, entrez in enumerate(PPI_nxG.nodes)}

    NODE_ID = {index: entrez for index, entrez in enumerate(PPI_nxG.nodes)}

    NODE_SCORE = {index: 0 for index in range(len(NODE_NEIGHBOR))}
    for entrez, score in (
        InputGeneSignature_subset.set_index("ENTREZID")["Frequency"].to_dict().items()
    ):
        NODE_SCORE[ID2POS[entrez]] = score * Scale_Score

    NODE_DEGREE = {idx: len(NODE_NEIGHBOR[entrez]) for idx, entrez in NODE_ID.items()}

    N_NODES = PPI_nxG.number_of_nodes()

    return (
        InputGeneSignature_subset,
        ID2POS,
        NODE_ID,
        NODE_SCORE,
        NODE_DEGREE,
        N_NODES,
    )


InputGeneSignature, ID2POS, NODE_ID, NODE_SCORE, NODE_DEGREE, N_NODES = (
    InputGenePreProcess(InputGeneSignature_Path=InputGeneSignature_Path)
)


def P_Connectivity(k_m, k_i, n):
    p_rv = hypergeom(N_NODES, n, k_i)
    return p_rv.cdf(min(k_i, n)) - p_rv.cdf(k_m - 1)


def FindModule(index, P_CUTOFF=5e-2):
    last_added_pos = random.randrange(0, N_NODES)
    module = [last_added_pos]
    module_id = {NODE_ID[last_added_pos]}
    score_sum = 0
    neighbors_id = set()

    while True:
        module_size = len(module)
        score_sum += NODE_SCORE[last_added_pos]
        module_score = (score_sum - module_size * MEAN_NODE_SCORE) / sqrt(module_size)

        neighbors_id |= NODE_NEIGHBOR[NODE_ID[last_added_pos]]
        neighbors_id -= module_id
        if not len(neighbors_id):
            break

        neighbors_pos = np.array([ID2POS[ID] for ID in sorted(neighbors_id)])
        qualified_pos = neighbors_pos[
            module_score * sqrt(module_size)
            + np.array([NODE_SCORE[pos] for pos in neighbors_pos])
            > module_score * sqrt(module_size + 1) + MEAN_NODE_SCORE
        ]
        if not len(qualified_pos):
            break

        k_m_ls = [len(NODE_NEIGHBOR[NODE_ID[pos]] & module_id) for pos in qualified_pos]
        k_i_ls = [NODE_DEGREE[pos] for pos in qualified_pos]
        qualified_csp_pos = [
            pos
            for pos, k_m, k_i in zip(qualified_pos, k_m_ls, k_i_ls)
            if P_Connectivity(k_m, k_i, module_size) <= P_CUTOFF
        ]
        if not len(qualified_csp_pos):
            break

        qualified_csp_score = np.array([NODE_SCORE[pos] for pos in qualified_csp_pos])
        max_pos_indices = np.where(qualified_csp_score == np.max(qualified_csp_score))[
            0
        ]
        last_added_pos = qualified_csp_pos[random.choice(list(max_pos_indices))]
        module.append(last_added_pos)
        module_id.add(NODE_ID[last_added_pos])

    module_nid[index] = module_id
    module_ns[index] = module_score
    module_len.append(len(module_id))


module_nid = {}
module_ns = {}
module_len = []

MEAN_NODE_SCORE = sum(NODE_SCORE.values()) / len(NODE_SCORE.values())
for index in tqdm(range(0, N_EXPER)):
    FindModule(index)

if not os.path.exists("./output"):
    os.makedirs("./output")

PPI_nxG, NODE_NEIGHBOR = InteractomePreProcess(remove_selfLoop=True)

InputGeneSignature, ID2POS, NODE_ID, NODE_SCORE, NODE_DEGREE, N_NODES = (
    InputGenePreProcess(InputGeneSignature_Path=InputGeneSignature_Path)
)

HGNC_ref = pd.read_csv("./HGNC.csv")
HGNC_ref = HGNC_ref.dropna(subset=["entrez_id"])

HGNC_ref["entrez_id"] = HGNC_ref["entrez_id"].astype(int)

HGNC_ref.set_index("entrez_id", inplace=True)

ID2NAME = HGNC_ref["symbol"].to_dict()


def GPSnet_FinalModule(SCORE_CUT=0.05, FREQ_CUT=0.1):
    module_score = np.concatenate(
        [
            np.array(list(module_ns.keys()))[:, None],
            np.array(list(module_ns.values()))[:, None],
        ],
        axis=1,
    )
    module_score = module_score[np.array(module_len) >= 10, :]
    sorted_module_score = module_score[module_score[:, 1].argsort()[::-1]]

    sel_module = sorted_module_score[0 : int(module_score.shape[0] * SCORE_CUT), 0]
    assemble_module = set()
    for mid in tqdm(sel_module):
        assemble_module |= set(module_nid[mid])

    node_freq = {}
    for nid in tqdm(assemble_module):
        for mid in sel_module:
            if nid in module_nid[mid]:
                if nid in node_freq:
                    node_freq[nid] += 1
                else:
                    node_freq[nid] = 1

    nA_net, nB_net = zip(
        *[
            (ID2NAME[nid], ID2NAME[mid])
            for nid in (assemble_module & set(ID2NAME.keys()))
            for mid in (NODE_NEIGHBOR[nid] & assemble_module & set(ID2NAME.keys()))
            if len(NODE_NEIGHBOR[nid] & assemble_module) > 0
            and node_freq[nid] > int(FREQ_CUT * len(sel_module))
        ]
    )

    G = nx.Graph()
    G.add_edges_from(list(zip(nA_net, nB_net)))
    nG_LCC = max(nx.connected_components(G), key=len)
    net_LCC = G.subgraph(nG_LCC)

    return module_score, net_LCC, node_freq


module_score, net_LCC, node_freq = GPSnet_FinalModule()


def save_set_to_file(filename, my_set):
    with open(filename, "w") as file:
        for item in my_set:
            file.write(str(item) + "\n")


os.makedirs("./output/", exist_ok=True)
Final_Module = set(net_LCC.nodes)

save_set_to_file("./output/DiseaseModuleSymbol.txt", Final_Module)
net_LCC_DiseaseModule = net_LCC.subgraph(Final_Module)
nx.write_edgelist(
    net_LCC_DiseaseModule, "./output/DiseaseModuleEdgelist.txt", data=False
)
