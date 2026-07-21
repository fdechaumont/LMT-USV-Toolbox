'''
Created on 15 juil. 2026

@author: eye
'''
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
from LMT.USV2.importer.vocThresholdsUtil import callTypesNames
from collections import Counter

# Function to calculate correlation coefficient between two arrays
def corr(x, y, **kwargs):
    
    # Calculate the value
    coef = np.corrcoef(x, y)[0][1]
    # Make the label
    label = r'$\rho$ = ' + str(round(coef, 3))
    
    # Add the label to the plot
    ax = plt.gca()
    ax.annotate(label, xy = (0.5, 0.05), size = 20, xycoords = ax.transAxes)
    

if __name__ == '__main__':
    """
    This script explores the existence of call types based on raw acoustic features extracted by USV Toolbox
    """
    #acoustic variables specific to Usv Toolbox
    acousticVariablesShort = [ "durationMs", "startFrequencyHz", "endFrequencyHz", "diffStartEndFrequencyHz",
                         "peakFrequency", "meanFrequencyHz", "minFrequency", "maxFrequency", 
                         "frequencyDynamicHz", "frequencyTVHz", "linearityIndex",
                         "nbModulation", "nbJump"]
    
    while True:

        question = "Do you want to:"
        question += "\n\t [1] examine the distribution of the acoustic variables extracted by USV Toolbox?"
        question += "\n\t [2] correlate acoustic variables?"
        question += "\n\t [3] examine the distribution of the call types?"
        question += "\n"
        answer = input(question)
        
        if answer == "1":
            path = "F:/17q21_31/usv_pairs_17q21"
            fileName = "usv_pairs_17q21_31_usvToolbox_acoustic_analysis.csv"
            
            file = path+"/"+fileName
            df = pd.read_csv(file, sep=";", header=0)
            
            nRow = 4
            nCol = 4
            k = 0
            fig, axes = plt.subplots(figsize=(4*nCol, 3*nRow), nrows=nRow, ncols=nCol)
               
            row = 0
            col = 0
            
            for variable in acousticVariablesShort:
                #plot the variable 
                ax = axes[row, col]
                sns.violinplot(df, y=variable, hue="genotype", ax=ax)
                if variable == "durationMs":
                    ax.hlines(10, colors="red", xmin=-0.5, xmax=0.5)
                    ax.hlines(50, colors="darkorange", xmin=-0.5, xmax=0.5)
                if variable == "frequencyDynamicHz":
                    ax.hlines(6500, colors="red", xmin=-0.5, xmax=0.5)
                    ax.hlines(20000, colors="darkorange", xmin=-0.5, xmax=0.5)
                if variable == "minFrequency":
                    ax.hlines(48000, colors="red", xmin=-0.5, xmax=0.5)
                
                k += 1   
                if col<nCol-1:
                    col+=1
                    row=row
                else:
                    col=0
                    row+=1
            
            fig.tight_layout()    
            fig.savefig( f"{path}/distribution_acoustic_variables_usvtoolbox.png" ,dpi=300)
            plt.close( fig )
            
            break
        
        if answer == "2":
            path = "F:/17q21_31/usv_pairs_17q21"
            fileName = "usv_pairs_17q21_31_usvToolbox_acoustic_analysis.csv"
            
            file = path+"/"+fileName
            df = pd.read_csv(file, sep=",", header=0)
            print(df.columns)
            
            selecteddf = df.loc[df["genotype"]=="wt-wt"]
            
            plt.rcParams["axes.labelsize"] = 24
            plt.rcParams["lines.markersize"] = 16
            
            # Create a pair grid instance
            grid = sns.PairGrid(data= selecteddf, vars = acousticVariablesShort, corner=True)
            
            # Map the plots to the locations
            grid.map_lower(plt.scatter, color="black", alpha=0.5)
            grid.map_lower(corr)
            grid.map_diag(plt.hist, bins = 40, edgecolor =  'w', color = 'black');
            #plt.text(x=4, y = 7, s=f'{species} dataset'.upper(), fontweight="bold", fontsize=14, horizontalalignment='left')
            
            #pp = sns.pairplot(data=selectedDfPair, hue="file", vars=experimenterList+softwareList, palette=filesColorPal[species], height=3, aspect=1)
            
            plt.legend().set_visible(False)
            
            #plt.show()
            plt.savefig(f"{path}/figure_correlation_analyses_usvtoolbox.png", dpi=300)
            
            break
        
        if answer == "3":
            path = "F:/17q21_31/usv_pairs_17q21"
            fileName = "usv_pairs_17q21_31_usvToolbox_acoustic_analysis.csv"
            
            file = path+"/"+fileName
            df = pd.read_csv(file, sep=",", header=0)
            print(df.head())
            
            results = {"pair": [], "genotype": [], "sex": [], "totalUsv": [], "totalComputed": []}
            for callType in callTypesNames:
                results[callType] = []
                
            pairList = pd.Series(Counter(df["pair"]))
            print(pairList.index[0])
            
            for k in range(len(pairList)):
                results["pair"].append(pairList.index[k])
                results["totalUsv"].append(pairList[k])
                selectedDf = df.loc[df["pair"] == pairList.index[k]]
                results["genotype"].append(list(selectedDf["genotype"])[0])
                results["sex"].append(list(selectedDf["sex"])[0])
                
                callsList = pd.Series(Counter(selectedDf["callType"]))
                print(callsList)
                total = 0
                for callType in callTypesNames:
                    try:
                        results[callType].append(callsList[callType])
                        total += callsList[callType]
                    except:
                        print(f"no such call type {callType}")
                        results[callType].append(0)
                results["totalComputed"].append(total)
                
            resultsDf = pd.DataFrame(results)
            resultsDf.to_csv(f"{path}/usvToolbox_calltypes_analyses.csv", index=False)
                
            
            break
        
    print("Job done.")
            
            