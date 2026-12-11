'''
This script converts a tetrahedral mesh created by TetGen or a triangle
mesh created by Triangle (by Jonathan Shewchuk) into a file in
the scda format that can be read in example/multi/overlap2.c by use
of the option -F filename.scd
It operates on the .ele and .node file of the tetgen output. For example,
if tetgen created files my_tet_mesh.ele and my_tet_mesh.node the conversion
could be invoked using

python tetgen_to_scda.py my_tet_mesh 3 b

The first parameter defines the name of the tetgen files, the second
parameter defines the dimension of the mesh and the optional third option
'b' creates a binary output file as needed for the example. Without 'b'
a completely human-readable .txt file will be created instead.
'''

import sys
import os
import decimal
import numpy as np
from decimal import *
from array import array
getcontext().prec = 6
         
def parse_element(fnodes, felems, fout, nodes, elems, i, output_binary):
    elem_array = elems[i].split()
    for j in range(1,len(elem_array)):
        node_index = int(elem_array[j]) # node_index of the (j-1)th node
        node_coords = np.array(nodes[node_index].split()[1:4]).astype(float) # np array of node coordinates
        node_coords[abs(node_coords)<1e-13]=0
        if output_binary == 0:
            fout.write('{: 10.6f}'.format(node_coords[0]))
            fout.write('{: 10.6f}'.format(node_coords[1]))
            fout.write('{: 10.6f}'.format(node_coords[2]))
        else:
            float_array =  array('d',node_coords)
            float_array.tofile(fout)
    if output_binary == 0:
        fout.write("\n")

def write_ascii(fout, text, output_binary, keyword):
    if output_binary == 0:
        fout.write(text)
    else:
        fout.close()
        fout = open (keyword + ".scd", 'a')
        fout.write(text)
        fout.close()
        fout = open (keyword + ".scd", 'ab')
    return fout

def convert_file(fnodes, felems, fout, dim, output_binary, keyword):
    # write file header
    fout = write_ascii(fout,
                       "scdata0 libsc -----------------\n" + 
                       "F " + str(dim) + "D mesh converted from tetgen-format ------------------------\n\n" + 
                       "=============================\n\n",
                       output_binary, keyword) 

    # write cell section
    nodes = fnodes.readlines()
    elems = felems.readlines()
    num_elems = int(elems[0].split()[0])
    num_coords = 3 * (len(elems[1].split()) - 1) # each corner has three coordinates, each line contains elem id and coords
    fout = write_ascii(fout,
                       "A Cells -------------------------------------------------------\n" +
                       "N " + str(num_elems) + " " + (28 - len(str(num_elems))) * "-" + "\n" +
                       "E " + str(num_coords * 8) + " " +  (28 - len(str(num_coords * 8))) * "-" + "\n",
                       output_binary, keyword) 
    i = 1
    while i < (num_elems + 1):
        parse_element(fnodes,felems,fout,nodes,elems,i,output_binary) 
        i = i + 1
        # output progress every 100000 elements
        if (i % 100000 == 0):
            sys.stdout.write ("\rConverted " + str(i) + " of " + str(num_elems) + " elements (" + str(int((i * 100)/num_elems)) + "%)")
            sys.stdout.flush ()

    # add padding according to scda specifications
    num_padding = 29 - (8 * num_coords * num_elems) % 32
    if num_padding == -1:
        num_padding = 29
    fout = write_ascii(fout, "\n" + num_padding * "=" + "\n\n", output_binary, keyword) 

def main():    
    if (len(sys.argv) > 3):
        assert sys.argv[3] == "b"
        output_binary = 1
    else:
        output_binary = 0
    if (len(sys.argv) > 2):
        keyword = sys.argv[1]
        dim = int(sys.argv[2])
        assert dim == 2 or dim == 3
    else:
        raise TypeError ("Pass name of file to convert (without file extension) and dimension")
    if output_binary == 0:
        fout = open (keyword + ".txt", 'w')
    else:
        fout = open (keyword + ".scd", 'wb')
    fnodes = open (keyword + ".node",'r')
    felems = open (keyword + ".ele",'r')
    convert_file (fnodes, felems, fout, dim, output_binary, keyword)
    fnodes.close ()
    felems.close ()
    fout.close ()

if __name__ == "__main__":
    main()
