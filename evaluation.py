import re
import time

from tqdm import tqdm
import tiktoken

import openai
openai.api_type = "azure"
openai.api_base = "******************************"
openai.api_version = "**************************"
openai.api_key = "*****************************" # Replace with your own OpenAI API Key

MAX_TOKENS = 127900
encoding = tiktoken.encoding_for_model("gpt-4o")

from utils import *

class evaluate:
    
    def __init__(self, enriched, context):
        self.enriched = enriched
        self.context = context
    
    # Define the system and score functions
    system = "You are an efficient evaluator for the pathway and the related context of experimental conditions."

    def get_score_to_context(self, context, name, definition, evidence, genes):
        return f"""
        Give me a float number (i.e., confidence score) within 0-10 (e.g., 8.25) to evaluate the revelance of pathway function to the biological context #{context}#. 
        The confidence score is used to denote how the important does the pathway participate in the development of disease mentioned in the context.
        
        You should evaluate this relevance based on two criteria.
        1, Pathway analysis: 
        Analyzing the curated functions of the pathway to explore whether it is directly or indirectly associated with the disease. 
        The directly relevance should have a higher score than the indirectly relevance. 
        If there is no association between pathway and the given context, the confidence score should be absolutely 0.00.
        Here is the pathway name: #{name}#
        Here is the function of the pathway: #{definition}#
        Here is the significant score of the given pathway enriched in the database: #{evidence}#
        
        2, Gene function exploration: 
        Considering the functional summary of every gene and investigate how many genes can be involved into the background context. 
        Also explore whether there is famous or well-known genes to the background context. If so, adjust the score higher appropriately.
        Here are the genes: #{genes}#
        """

    style = f"""
    Summarize the final result in the below format:
    PATHWAY: <pathway name> #&# TERM ID: <term ID> #&# SCORE: <confidence score>
    """
    
    instruction = f"""
    Don't contain any unnecessary words such as "Summary: " in the final result.
    Extract the standard ID from the pathway name if it has, or annotate "N/A" if there is no standard ID.
    
    I will give you an output example 
    PATHWAY: Cell Cycle #&# TERM ID: GO:0007049 #&# SCORE: 0.75
    
    Only give a float number in the "SCORE: " field and do not insert any texts.
    """  
    
    def pathway_confidence(self, context, ptwname, definition, pvalue, genes):
        prompt = self.get_score_to_context(context, ptwname, definition, pvalue, genes) + self.style + self.instruction
        tokens = encoding.encode(prompt)
        narrow_prompt = encoding.decode(tokens[:MAX_TOKENS])
        message = [
            {"role": "system", "content": self.system},
            {"role": "user", "content": narrow_prompt}
        ]
        time.sleep(2)
        output = openai.ChatCompletion.create(
            engine="gpt-4o", # gpt-35-turbo
            messages=message,
            temperature=0,
        )
        output = output.choices[0]["message"]["content"]
            
        return output

    def main(self):
        print(f"Annotating Enriched Pathways Based On The Background Context ##{self.context}##......\n")
        
        save = {}
        for pathway in tqdm(self.enriched[0:100]): #{"term": key, "p-value": value[0], "overlapping genes": value[1], "database": value[2]}
            name = pathway["term"]
            try:
                func_label, func_def = query_ols_by_name(name)
                description = f"The most similar biological function to the given pathway is {func_label}, its functional description is {func_def}"
            except:
                description = f"No definition available."
            
            p_value = pathway["p-value"]
            database = pathway["database"]
            pathway_genes = pathway["overlapping genes"]
            
            try:
                result = self.pathway_confidence(self.context, name, description, p_value, pathway_genes)
                assert len(result.split("#&#")) == 3
                new_name = result.split("#&#")[0].split("PATHWAY: ")[-1]
                standard_term = result.split("#&#")[1].split("TERM ID: ")[-1]
                confidence_score = result.split("#&#")[2].split("SCORE: ")[-1]
                # analysis = result.split("#&#")[3].split("ANALYSIS: ")[-1]
                
                if confidence_score:
                    number_pattern = r'\d+\.?\d*'
                    confidence_score = re.findall(number_pattern, confidence_score)
                    if confidence_score:
                        confidence_score = confidence_score[0]  # Use the first match
                    else:
                        confidence_score = "0.00"  # Default if no match is found
                else:
                    confidence_score = "0.00"
                
                # save_key = new_name + " @from@ " + database    
                if new_name not in save.keys(): 
                    save[new_name] = {"ID": standard_term, "Genes": pathway_genes, "Significant Score (Context)": confidence_score, "P-value (Enrichment)": p_value, "Source": database}
                else:
                    if float(p_value) < save[new_name]["P-value (Enrichment)"] and database == save[new_name]["Source"]:
                        save[new_name] = {"ID": standard_term, "Genes": pathway_genes, "Significant Score (Context)": confidence_score, "Source": database}
                    else:
                        continue
                    
            except KeyError as KE:
                print(f"=There is an error {KE} when scoring the pathway #{name}# to the background disease. Will skip it.=")
                continue
            
            except Exception as E:
                print(f"=There is an error {E} when scoring the pathway #{name}# to the background disease. Will automatic retry it.=")
                sign = 1
                while sign <= 3:
                    result = self.pathway_confidence(self.context, name, description, p_value, pathway_genes)
                    if len(result.split("#&#")) == 3:
                        new_name = result.split("#&#")[0].split("PATHWAY: ")[-1]
                        standard_term = result.split("#&#")[1].split("TERM ID: ")[-1]
                        confidence_score = result.split("#&#")[2].split("SCORE: ")[-1]
                        # analysis = result.split("#&#")[3].split("ANALYSIS: ")[-1]
                        if confidence_score:
                            number_pattern = r'\d+\.?\d*'
                            confidence_score = re.findall(number_pattern, confidence_score)
                            if confidence_score:
                                confidence_score = confidence_score[0]  # Use the first match
                            else:
                                confidence_score = "0.00"  # Default if no match is found
                        else:
                            confidence_score = "0.00"
                    
                        if new_name not in save.keys(): 
                            save[new_name] = {"ID": standard_term, "Genes": pathway_genes, "Significant Score (Context)": confidence_score, "P-value (Enrichment)": p_value,"Source": database}
                        else:
                            if float(p_value) < save[new_name]["P-value (Enrichment)"] and database == save[new_name]["Source"]:
                                save[new_name] = {"ID": standard_term, "Genes": pathway_genes, "Significant Score (Context)": confidence_score, "P-value (Enrichment)": p_value, "Source": database}
                            else:
                                continue
                        sign = 4
                        
                    else:
                        sign += 1
                print(f"=There is an error {E} when scoring the pathway #{name}# to the background disease. Will skip it.=")
                           
        save_sort = dict(sorted(save.items(), key=lambda item: float(item[1]["Significant Score (Context)"]), reverse=True))

        return save_sort