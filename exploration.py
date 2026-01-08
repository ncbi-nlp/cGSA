import time

from tqdm import tqdm
import tiktoken

import torch
from torch import Tensor
from transformers import AutoTokenizer, AutoModel

import requests
import openai
openai.api_type = "azure"
openai.api_base = "****************************"
openai.api_version = "************************"
openai.api_key = "**************************"  # Replace with your own OpenAI API Key

MAX_TOKENS = 127900  #3996
encoding = tiktoken.encoding_for_model("gpt-4o")

from utils import *

model = AutoModel.from_pretrained("ncbi/MedCPT-Query-Encoder")
tokenizer = AutoTokenizer.from_pretrained("ncbi/MedCPT-Query-Encoder")

class annotate:
    
    def __init__(self, raw_genes, scored_community, context, species, threshold): #scored_community gsea_community
        self.raw_genes = raw_genes
        self.scored_community = scored_community
        self.context = context
        self.species = species
        self.threshold = threshold
    
    system = "You are an efficient assitant for a biologist to explore the representative biological pathways of the inteacting genes based on the context."

    def get_prompt(self, genes, summary, context, pathways): #
        return f"""
        I have obtained some genes, which are functional related to the experimental conditions and configurations. 
  
        I also obtained some candidate biological functions involving pathways, GO terms, disease ontologies, etc., which are enriched from the biological databases.
        Your task is to summarize the most representative biological function of the interacting genes based on the given experimental context.

        Let's think step by step:
        First, categorize those candidate functions with the similar biological mechanism together based on the experimental context.
        Second, write a critical analysis for every category based on the provided analysis of each function to summarize the most representative function name. 
        Third, synthesize function names of different categories and propose the most significant name associated with the experimental context.
        Last, write a critical analysis for the interacting genes and investigate whether the final proposed name can be supported by the gene functions.
        
        For the proposed name, its biological functions must be very related to the context.
        It also should be concise and close to the phrase of the enriched terms as much as possible. To this end, you can use the gene ontology term to adjust the proposed name.
        
        I will give you one example:
        for the interacting genes: CCNB1,RRM2B,PPP2R1B,BIRC5,CDC16,RRM2,BORA,NUF2
        they are overlapped with the pathways in the context of "Enrichment analysis for genes of melanoma disease": cell cycle; cell cycle, mitotic; mitotic prometaphase, 
        these pathways can be categoried as "cell cycle; cell cycle, mitotic;" and "mitotic prometaphase;cell cycle, mitotic",
        these two categories are summarized as "cell cycle" and "mitotic" that match the "cell cycle, mitotic" in the enrichment analysis
        so the proposed pathway name (or GO term) can be "mitotic cell cycle", which is also indeed related to the context
        after this, the biological process analyzed from the interacting genes is "cell cycle", which is very similar to the proposed name.
        by considering the context again, the final pathway name (or GO term) is confirmed as "mitotic cell cycle"
        
        Here are the genes: #\n{genes}\n# 
        Here is the experimental context: #\n{context}\n#
        Here are candidate terms and their corresponding information (separated by ;): #\n{pathways}\n#
        Here are functional descriptions of these genes: #\n{summary}\n#
        """
    
    instruction = f"""
        The presented term must be close to the standard curated name. 
        Importantly: Do not only use the abbservation name.
        Only return a single brief name without any unnecessary words such as "in brain sex differences".
        Don't append the disease name at the end of the proposed name.
        Return the biological process with starting the guidance word "Phenotype:". 
    """ 
    # Start the confidence score with the message "Significant:".
    # Start the analysis with the message "Analysis:".
    # The contents in "Analysis:" can not contain the "#&#" characters.

    style = f"""
        Organize the results in the below format.
        Phenotype: <proposed biological pathway name>
        """ 
        # Phenotype: <proposed biological pathway name> #&&# Significant: <confidence score> #&&# Analysis: <comprehensive analysis>

    def phenotype_exploration(self, genes, summary, context, pathways):
        prompt = self.get_prompt(genes, summary, context, pathways) + self.instruction + self.style #+ self.get_score(context)
        tokens = encoding.encode(prompt)
        narrow_prompt = encoding.decode(tokens[:MAX_TOKENS])
        message = [
            {"role": "system", "content": self.system},
            {"role": "user", "content": narrow_prompt}
        ]
        time.sleep(2)
        output = openai.ChatCompletion.create(
            engine="gpt-4o", #gpt-35-turbo
            messages=message,
            temperature=0,
        )
        output = output.choices[0]["message"]["content"]
        
        return output

    def cos_sim(self, a: Tensor, b: Tensor):
        """
        Computes the cosine similarity cos_sim(a[i], b[j]) for all i and j.
        :return: Matrix with res[i][j]  = cos_sim(a[i], b[j])
        """
        if not isinstance(a, torch.Tensor):
            a = torch.tensor(a)

        if not isinstance(b, torch.Tensor):
            b = torch.tensor(b)

        if len(a.shape) == 1:
            a = a.unsqueeze(0)

        if len(b.shape) == 1:
            b = b.unsqueeze(0)

        a_norm = torch.nn.functional.normalize(a, p=2, dim=1)
        b_norm = torch.nn.functional.normalize(b, p=2, dim=1)
        return torch.mm(a_norm, b_norm.transpose(0, 1))

    def compute_similarity_score(self, reference, prediction):
        with torch.no_grad():
            # tokenize the queries
            encoded_agent = tokenizer(
                [reference, prediction], 
                truncation=True, 
                padding=True, 
                return_tensors='pt', 
                max_length=64,
            )
        # encode the queries (use the [CLS] last hidden states as the representations)
        embeds = model(**encoded_agent).last_hidden_state[:, 0, :] 
        score = self.cos_sim(embeds[0], embeds[1])
        
        return float(score.tolist()[0][0])
    
    def get_candidate_genes(self, genes, limit=50, cutoff=0.95):

        string_api_url = "https://version-11-5.string-db.org/api"
        output_format = "tsv-no-header"
        method = "interaction_partners"

        my_genes = list(genes.split(","))
        request_url = "/".join([string_api_url, output_format, method])
        params = {
            "identifiers" : "%0d".join(my_genes), # your protein
            "species" : self.species, # species NCBI identifier  MUS: 10090 HOMO: 9606
            "limit" : limit,
            "caller_identity" : "www.awesome_app.org" # your app name
        }
        candidate = set()
        response = requests.post(request_url, data=params)
        for line in response.text.strip().split("\n"):
            l = line.strip().split("\t")
            query_name = l[2]
            partner_name = l[3]
            score = l[5]
            if float(score) > cutoff:
                candidate.add(query_name)
                candidate.add(partner_name)
            else:
                continue
            
        return candidate
        
    def main(self):
        respond = []
        for genes in tqdm(self.scored_community.keys()):
            temp, path_info = [], []
            for pathway, value in self.scored_community[genes].items():
                ori_genes = value["Genes"]
                c_score = value["Significant Score (Context)"]
                
                if float(c_score) > self.threshold:
                    temp.append(f"The pathway {pathway} contains genes {ori_genes}, wiht a significant score of {c_score}.")
                    path_info.append({"Term":pathway, "Intersection":ori_genes, "Significant Score":c_score})
                else:
                    continue
                
            if len(path_info) == 0:
                continue
            else:
                pathways = "; ".join(temp)
                genes = ",".join(sorted(genes.split(",")))
                gene_summary = {}
                for gene in genes.split(","):
                    summary = query_summary_by_gene(gene, self.species)
                    gene_summary[gene] = summary

                response = self.phenotype_exploration(genes, summary, self.context, pathways)
                # print(response)
                try:      
                    res_pheno = response.split("Phenotype:")[-1].replace("*", "").strip()
                    
                    signal = True
                    db_match = []
                    for candidate in path_info:
                        if res_pheno.title() == candidate["Term"].strip().title():
                            enriched_term = candidate["Term"]
                            enriched_genes = candidate["Intersection"]
                            db = value["Source"]
                            db_match.append({"Enriched Term":enriched_term, "Enriched Genes":enriched_genes, "Database": db})
                            signal = False
                            break
                        
                    if signal:
                        current_sim = 0
                        for candidate in path_info:
                            similarity = self.compute_similarity_score(res_pheno, candidate["Term"])
                            if float(similarity) > float(current_sim):
                                current_sim = similarity
                                enriched_term = candidate["Term"]
                                enriched_genes = candidate["Intersection"]
                                db = value["Source"]
                            else:
                                continue
                        db_match.append({"Enriched Term":enriched_term, "Enriched Genes":enriched_genes, "Database": db})
                    
                    try:
                        candidate = self.get_candidate_genes(genes)
                        net_genes = ",".join(sorted(list(candidate & self.raw_genes)))
                    except:
                        net_genes = genes
                    
                    if net_genes == "" or net_genes.lower() == "nan" or len(net_genes.split(","))<len(genes.split(",")):
                        phenotype = {"Phenotype": res_pheno, "Genes": genes, "Candidate": genes, "Pathway": db_match}
                    else:
                        phenotype = {"Phenotype": res_pheno, "Genes": genes, "Candidate": net_genes, "Pathway": db_match}
                    
                    respond.append(phenotype)
                    
                except Exception as E:
                    continue

        return respond
            
    
    