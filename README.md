# crossSection.py

## load_endf_section :
Loads the json data files obtained from the IAEA website (we are using JEFF-4.0)

## interpolate_cross_section :
Interpolates the data for the given point. Usefull to fill in the gaps between datapoints if needed.

## crossSection :

Loads the data file with load_endf_section and gets all needed data points through the interpolation function

# halfLife.py

Loads the according json file and extracts the needed data

# molarMass.py

Reads in the molar_masses dictionary. The dictionary is created with print_mm_dict.py which uses the output of crawler.py.
crawler.py fetches the right pages and downloads the html. From these html files print_mm_dict.py extracts the usefull data with a regex and prints the dictionary to the console to be copied to the molarMass python file.
Works this way to not load a file each time a request for a molar mass is made.

# reactorModel.py

## function :

Implements the ODE for our reactor.

## euler_explicite :

In the name.

## print_data :

Utility function to check intital data.

## compute_initial_conditions :

Get the initial conditions from the input.
