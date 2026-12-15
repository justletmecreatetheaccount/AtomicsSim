import json

def halfLife(X, Transfo):
    """
    Return the half life of a nuclide or nucleon for a specific transformation
    Data available on http://wwwndc.jaea.go.jp/NuC/ (more precisely: http://wwwndc.jaea.go.jp/CN14/index.html)

    ----------------
    :param X: string
        nuclide or nucleon (for a neutron), that follows the atomic notation of the element,
        i.e.: for the Uranium 235, X = 'U235'
    :param Transfo: string
        name of the considered transformation, should be one of the following in the list
        ['Alpha', 'BetaMinus', 'BetaPlus', 'Gamma']
    :return: the half life of X for the transformation Transfo in seconds
        if the nuclide does not decay with that transformation will return negative halflife
    """

    # Your work : here
    file_name = format("data/" + X.upper() + "_Decay.json")
    with open(file_name) as f:
        data = json.load(f)

    modes = data["DecayModes"]
    Transfo_to_RTYP = {
        "BetaMinus" : "1",
        "BetaPlus" : "2",
        "Gamma" : "3",
        "Alpha" : "4",
    }

    present = False

    for mode in modes:
        if Transfo_to_RTYP[Transfo] == mode["RTYP"]:
            present = True

    if present:
        hl = data["T12s"]
    else:
        hl = -1
            

    # ==================================  Check arguments  ==================================
    #  Check that the nucleon/nuclide asked, and that the associated transformation exists in the database
    elements = ['Th232', 'Th233', 'Pa233',
                'U233', 'U235', 'U236', 'U237', 'U238', 'U239',
                'Np239',
                'Pu239', 'Pu240', 'Pu241', 'Pu242', 'Pu243',
                'Am241', 'Am242', 'Am243', 'Am244', 'Am245',
                'Cm242', 'Cm243', 'Cm244', 'Cm245',
                'Xe135']

    if X not in elements:
        print('\n WARNING : There is no database for element ', X, '. \n Please check function information')

     # Check whether the transformation exists or not
    if Transfo != 'Alpha' and Transfo != 'BetaMinus' and Transfo != 'BetaPlus' and Transfo != 'Gamma': # Transfos Gamma très courtes
        print('\n WARNING : These transformation are not implemented :', Transfo, '.\n Please check function information')

    # hl = 0.

    return hl

# Try your function
# hl = halfLife(X='Pa233', Transfo='BetaMinus')
