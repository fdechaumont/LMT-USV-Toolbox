'''
Created on 13 juil. 2026

@author: eye
'''

#max duration for short calls
VOC_DURATION_LOW = 10

#min duration for long calls
VOC_DURATION_HIGH = 50

#threshold for low frequency component
VOC_MIN_FREQUENCY = 48000

#max frequency range for flat calls
VOC_FQ_RANGE_LOW = 6500

#min frequency rage for modulated calls
VOC_FQ_RANGE_HIGH = 20000

#names of call types (duration-frequency modulation-low frequency component)
callTypesNames = ["short",
                  "medium-flat-low", "medium-flat-high",
                  "medium-medium-low", "medium-medium-high",
                  "medium-modulated-low", "medium-modulated-high",
                  "long-flat-low", "long-flat-high",
                  "long-medium-low", "long-medium-high",
                  "long-modulated-low", "long-modulated-high"
    ]