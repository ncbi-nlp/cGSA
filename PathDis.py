import json
import os
import pandas as pd
import numpy as np

from collections import defaultdict
from torch import sigmoid
from tqdm import tqdm

from utils import *
from extraction import cluster
from enrichment import enrich
from evaluation import evaluate
from exploration import annotate
from exploration_no_community import annotate_without_community
from confidence import scoring


DB = {
    "GOBP": ["GO_Biological_Process_2023"],
    "GOMF": ["GO_Molecular_Function_2023"],
    "GOCC": ["GO_Cellular_Component_2023"],
    "KEGG": ["KEGG_2016","KEGG_2019_Human","KEGG_2019_Mouse"],
    "MSigDB": ["MSigDB_Hallmark_2020", "MSigDB_Oncogenic_Signatures", "MSigDB_Computational"],
    "Reactome": ["Reactome_2022"],
    "Enrichment": ["GO_Biological_Process_2023", "GO_Molecular_Function_2023", "GO_Cellular_Component_2023"],
    "Pathway": ["KEGG_2016", "WikiPathways_2016", "Reactome_2022", "MSigDB_Hallmark_2020", "Panther_2016"],
    "Disease": ["DisGeNET", "OMIM_Expanded"],
    "Family": ["Pfam_Domains_2019"],
}

DB_1 = {
    "GOBP": ["GO_Biological_Process_2013"],
    "GOMF": ["GO_Molecular_Function_2013"],
    "GOCC": ["GO_Cellular_Component_2013"],
    "KEGG": ["KEGG_2016"],
    "MSigDB": ["MSigDB_Computational"],
    "Reactome": ["Reactome_2016"],
    "Enrichment": ["GO_Biological_Process_2013", "GO_Molecular_Function_2013", "GO_Cellular_Component_2013"],
    "Pathway": ["KEGG_2016", "WikiPathways_2016", "Reactome_2016", "MSigDB_Hallmark_2020", "Panther_2016"],
    "Disease": ["DisGeNET"],
    "Family": ["Pfam_InterPro_Domains"],
}

if __name__ == "__main__":
    alldata = pd.read_excel("Data/demo.xlsx", sheet_name="Sheet1", header=0, index_col=None)
    print(f"THERE ARE TOTAL {len(alldata)} GENE SETS NEED TO BE PROCESSED!")
    p_threshold = 0.001
    ptw_threshold = 6.00
    
    start, end = 0, 100000000
    co_scores = []
    for id, topic, db, context, genes, species in zip(alldata["PMC"][start:end], alldata["Topic"][start:end], alldata["Database"][start:end], alldata["Context"][start:end], alldata["Gene List"][start:end], alldata["Species"][start:end]):
        ## build the save path for results
        id = id.replace(" ","")
        if not os.path.exists(f"cGSA_Results/{id}/"):
            os.makedirs(f"cGSA_Results/{id}/")
        savepath = f"cGSA_Results/{id}/"

        results = {}
        print(f"No. #{start+1}: Gene Set from the PubMed Article ##{id}## is Processing...")    
        genes = (re.sub(r'[,\;\s]+', ',', genes)).split(",")
        for ind in range(len(genes)):
            if "_" in genes[ind]:
                genes[ind] = genes[ind].split("_")[1]
        genes = set(genes)
        print(f"There are {len(genes)} genes in total!") 
        

        print("===First Step: Detect the communities from GGI network of the Given Genes===\n")
        community_detection = cluster(genes, species)
        communities = community_detection.main()
        if len(communities) < 1:
            communities = [list(genes)]
        
        updated_communities = []
        for comm in communities:
            comm_mapping = set(comm).intersection(genes)
            updated_communities.append(list(comm_mapping))  
        updated_communities = sorted(updated_communities, key=len, reverse=True)
            
        with open(savepath+"Communities.json", "w") as wf:
            json.dump(updated_communities, wf, indent=4)

        print("===Second Step: Traditional GSEA for Gene List in Every Community===\n")
        print(f"There are {len(updated_communities)} Communities need to be GSEA!")
        
        databases = []
        for term in db.split(";"):
            databases.extend(DB[term])
        databases = list(set(databases))
        print(f"These databases {databases} will be called for traditional enrichment!")
        
        enriched_communities = {}
        for community in tqdm(updated_communities):
            gsea = enrich(community, species, databases, p_threshold)
            enrichment = gsea.main()
            enriched_communities[",".join(community)] = enrichment
        with open(savepath+"Tradition_GSEA.json", "w") as wf:
            json.dump(enriched_communities, wf, indent=4)
        
        print("===Third Step: Contextual Evaluation for Pathways Obtained from Traditional GSEA===\n")
        print(f"There are {len(enriched_communities)} Communities need to be scored!")
        evaluated_communities = {}
        for e_com_key in enriched_communities.keys():
            e_com_value = enriched_communities[e_com_key]
            evalutation = evaluate(e_com_value, context)
            eva_coms = evalutation.main()
            evaluated_communities[e_com_key] = eva_coms  
        with open(savepath+"Context_GSEA.json", "w") as wf:
            json.dump(evaluated_communities, wf, indent=4)
                
        print(f"===Forth Step: Summarize the Representative Pathways to the Input Genes Based on the Context: {context}===")
        summarized = {}
        annotate_pathway = annotate(genes, evaluated_communities, context, species, ptw_threshold)
        discovered_pathways = annotate_pathway.main()
        unified_results = unify_pathways(discovered_pathways)
        summarized[id] = unified_results
        with open (savepath+"Summarized_Results.json", "w") as wf:
            json.dump(summarized, wf, indent=4)
        
        print(f"===Fifth Step: Scoring the Representative Pathways Based on the Context: {context}===")
        SCORE = scoring(summarized[id], context, topic)
        scored_pathways = SCORE.main()
        results[id] = scored_pathways
        with open (savepath+"Summarized_Results_Refine_with_Scores.json", "w") as wf:
            json.dump(results, wf, indent=4)
        
        start += 1
        
    print(f"ALL {len(alldata)} GENE SETS ARE FINISHED!")
