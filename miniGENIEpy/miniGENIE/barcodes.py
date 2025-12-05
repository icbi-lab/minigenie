import re

def generate_barcode(length):

    l1 = ['a', 'c', 'g', 't']

    barcode_list = []
    n_hp = 4

    hps = str(n_hp) 
    pat = re.compile('a{'+hps+',}|c{'+hps+',}|g{'+hps+',}|t{'+hps+',}')
