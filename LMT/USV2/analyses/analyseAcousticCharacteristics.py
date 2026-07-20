'''
Created on 4 juin 2025

@author: eye
'''
from lmtanalysis.FileUtil import getFilesToProcess,\
    getJsonFilesWithSpecificNameToProcess
import sqlite3
from lmtanalysis.Animal import AnimalPool
from lmtanalysis.Util import getStartTestPhase
from lmtanalysis.Measure import oneMinute
from lmtanalysis.Event import EventTimeLine
import json
import os
import copy

def filterVocEventInTimeline( vocTimeLine ):
    vocToRemove = []
    
    for vocEvent in vocTimeLine.eventList:
        print(f"vocEvent: {vocEvent.startFrame}, {vocEvent.metadata['peakFrequency']}, {len(vocToRemove)}")
        if vocEvent.metadata["peakFrequency"] < 50000:
            vocToRemove.append( vocEvent )
    
    for vocEvent in vocToRemove:
        vocTimeLine.eventList.remove(vocEvent)
    
                

if __name__ == '__main__':
    acousticVariablesShort = [ "durationMs", "startFrequencyHz", "endFrequencyHz", "diffStartEndFrequencyHz",
                         "peakFrequency", "meanFrequencyHz", "minFrequency", "maxFrequency", "frequencyDynamicHz", "frequencyTVHz", "linearityIndex",
                         "nbModulation", "nbJump", "peakPower", "meanPower", "minPower", "callType"
                   ]
    while True:

        question = "Do you want to:"
        question += "\n\t [1] extract acoustic variables (save json file)?"
        question += "\n\t [2] analyse acoustic variables (on previously saved json files)?"
        question += "\n"
        answer = input(question)
        
        if answer == "1":
            """ extract the acoustic features of USVs """
            durationExp = 2*oneMinute
            #select files for analyses
            files = getFilesToProcess()
            
            #initialize dictionary to store data in a dictionary
            data = {}
            for sex in ["male", "female"]:
                data[sex] = {}
                for condition in ["experimental", "control"]:
                    data[sex][condition] = {}
                    for encounter in [1, 2, 3, 4]:
                        data[sex][condition][encounter] = {}
                        
            #initialise dictionary to be converted in dataframe
            dataDf = {}
            colNames = ["sex", "genotype", "pair", "condition", "encounter"] + acousticVariablesShort
            for col in colNames:
                dataDf[col] = []
                
            #extract data from files
            for file in files:
                head, tail = os.path.split(file)
                connection = sqlite3.connect(file)
                pool = AnimalPool()
                pool.loadAnimals(connection)
                tmin = getStartTestPhase(pool)
                tmax = tmin + durationExp
                
                sexFile = pool.animalDictionary[1].sex
                genotypeFile = pool.animalDictionary[1].genotype
                rfid1 = int(pool.animalDictionary[1].RFID[-7:])
                rfid2 = int(pool.animalDictionary[2].RFID[-7:])
                minRFID = min(rfid1, rfid2)
                maxRFID = max(rfid1, rfid2)
                pairFile = "{}-{}".format(minRFID, maxRFID)
                conditionFile = pool.animalDictionary[1].condition
                encounterFile = pool.animalDictionary[1].encounter
                
                #initialise the data list for the specific file:
                data[sexFile][conditionFile][encounterFile][pairFile] = {}
                for variable in acousticVariablesShort:
                    data[sexFile][conditionFile][encounterFile][pairFile][variable] = []
                
                #upload the voc timeline:
                vocTimeLine = EventTimeLine( connection, "Voc", minFrame = tmin, maxFrame = tmax, loadEventIndependently = True )
                print("voc events: ", len(vocTimeLine.eventList))
                
                #filter voc timelines:
                filterVocEventInTimeline( vocTimeLine )
                print("Nb of voc events after filtering: ", len(vocTimeLine.eventList))
                
                #extract the acoustic features of each vocalisation:
                for vocEvent in vocTimeLine.getEventList():
                    dataDf['sex'].append(sexFile)
                    dataDf['genotype'].append(genotypeFile)
                    dataDf['pair'].append(pairFile)
                    dataDf['condition'].append(conditionFile)
                    dataDf['encounter'].append(encounterFile)
                    for variable in acousticVariablesShort:
                        data[sexFile][conditionFile][encounterFile][pairFile][variable].append( vocEvent.metadata[variable] )
                        dataDf[variable].append(vocEvent.metadata[variable])
    
                #Create a json file to store the computation
                with open(f"{head}/{tail[0:-4]}_acousticAnalysisDf.json", 'w') as fp:
                    json.dump( dataDf, fp, indent=4 )
                with open(f"{head}/{tail[0:-4]}_acousticAnalysis.json", 'w') as fp:
                    json.dump( data, fp, indent=4 )
                print("json file with acoustic measurements created.")
    
            break
        
        if answer == "2":
            """ extract the acoustic features of USVs """
            files = getJsonFilesWithSpecificNameToProcess("acousticAnalysisDf")
            
            #initialise dictionary to be converted in dataframe
            df = {}
            colNames = ["sex", "genotype", "pair", "condition", "encounter"] + acousticVariablesShort
            for col in colNames:
                df[col] = []
                
            #merge the dictionaries  
            for file in files:
                for col in file.keys():
                    df[col].extend( file[col] )
                    
            
            
    print("Job done.")            