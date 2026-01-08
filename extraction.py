import pandas as pd
import networkx as nx
import time
from tqdm import tqdm
import requests

from edmot.edmot import EdMot


class cluster:
    
    def __init__(self, genes, species):
        self.genes = genes
        self.species = species
    
    def complement_sampling(self, input_list, step=1000, overlap=200):
        sampled_list = []
        length = len(input_list)
        # Calculate ranges based on the length of the input list
        start = 0
        while start < length:
            end = min(start + step + overlap, length)
            sampled_list.append(input_list[start:end])
            start += step
        
        return sampled_list
    
    
    def get_background_genes(self, input_genes, cutoff=0.9):
        string_api_url = "https://version-11-5.string-db.org/api"
        output_format = "tsv-no-header"
        method = "interaction_partners"

        request_url = "/".join([string_api_url, output_format, method])
        params = {
            "identifiers" : "%0d".join(input_genes), # your protein
            "species" : self.species, # species NCBI identifier 
            "caller_identity" : "www.awesome_app.org" # your app name
        }

        response = requests.post(request_url, data=params)
        
        related = set()
        try:
            for line in response.text.strip().split("\n"):
                l = line.strip().split("\t")
                if float(l[5]) > cutoff and len(related) < int(2000-len(self.genes)):
                    related.add(l[3])
            return related

        except:
            return related

    def find_ppi(self, gene_list, cutoff=0.05):
        string_api_url = "https://version-11-5.string-db.org/api"
        output_format = "tsv-no-header"
        method = "network" 
        
        time.sleep(1)
        request_url = "/".join([string_api_url, output_format, method])
        params = {
            "identifiers" : "%0d".join(gene_list), # your protein
            "species" : self.species, # species NCBI identifier MUS: 10090; HOMO: 9606
            "caller_identity" : "www.awesome_app.org" # your app name
        }
        response = requests.post(request_url, data=params)
        # print(response.text.strip().split("\n"))
        result = []
        try:
            for line in response.text.strip().split("\n"):
                l = line.strip().split("\t")
                p1, p2 = l[2], l[3]
                ## filter the interaction according to combined score
                score = float(l[10])
                if score > cutoff:
                    if [p1, p2, score] in result:
                        continue
                    else:
                        result.append([p1, p2, score])
            return result
        
        except:
            return result
    
    def get_communities_edmot(self, G, component=3, cutoff=150):
        memberships = EdMot(G, component, cutoff).fit()
        
        communities = {}
        for key in memberships.keys():
            if memberships[key] in communities.keys():
                communities[memberships[key]].append(key)
            else:
                communities[memberships[key]] = [key]
        
        result = []
        for ind, value in communities.items():
            if value in result:
                continue
            else:
                result.append(value)

        result_sorted = sorted(result, key=len, reverse=True)
        return result_sorted
    
    
    def main(self):
        if len(self.genes) > 2000:
            print(f"There are {len(self.genes)} (over limitation) genes are used to construct the interaction network. Will active the BATCH processing")
            batches = self.complement_sampling(list(self.genes))
        else:
            print(f"There are {len(self.genes)} genes are used to construct the interaction network.")
            batches = [list(self.genes)]
            
        ppi = []    
        for batch in batches:
            batch_ppi = self.find_ppi(batch)
            if len(batch_ppi) > 0:
                ppi.extend(batch_ppi)
            else:
                continue
             
        df_ppi = pd.DataFrame(ppi, columns=["Source", "Target", "Weight"])
        G_ppi = nx.from_pandas_edgelist(df_ppi, source='Source', target='Target', edge_attr=True, create_using=nx.Graph())

        if len(list(G_ppi.nodes())) > int(0.3*len(self.genes)):
            print(f"The number of triplets identified from the PPI network is {len(ppi)}.\n")
            communities = self.get_communities_edmot(G_ppi)
        else:
            back_set = self.get_background_genes(list(self.genes))
            expanded_genes = self.genes.union(back_set)
            expand_ppi = self.find_ppi(list(expanded_genes))

            print(f"The number of triplets identified from the PPI network with background genes is {len(expand_ppi)}.\n")
            df_expand_ppi = pd.DataFrame(expand_ppi, columns=["Source", "Target", "Weight"])
            G_expand_ppi = nx.from_pandas_edgelist(df_expand_ppi, source='Source', target='Target', edge_attr=True, create_using=nx.Graph())
            communities = self.get_communities_edmot(G_expand_ppi)
            
        return communities
            