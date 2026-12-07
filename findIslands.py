import math, random, sys
import fasta
import numpy as np
from context import *

def predictSeq(seq, transD = {}, oldLL = None):
    bases = ['A', 'C', 'G', 'T']
    if transD == {}:
        # then initialize as and es
        for i in bases:
            for j in bases:
                transD[i + j] = np.random.random()
        oldEs = np.ones(size=(2, 4))# Without island A, C, G, T; Within island A, C, G, T


    # calculate the dp table
    # p is the sum of the last two
    # f and b iterate through

    # newLL = #...
    # newAs = #...
    # newEs = #...
    if newLL - oldLL < threshold:
        return newAs, newEs, newLL
    else:
        return predictSeq(seq, newAs, newEs, newLL)

def forward(seq, transD):
    ''' Takes sequence seq and matrix of transition probabilities transD, uses forward algorithm to fill in a score table and backtracking table, returns those two tables'''
    scM = [
        [math.log(0.5)],
        [math.log(0.5)]
    ]
    btM = [[None], [None]]
    for i, val in enumerate(seq):
        if i == 0:
            continue

        last = seq[i - 1]

        p_nono = transD[last.upper() + val.upper()] + scM[0][-1]
        p_noyes = transD[last.upper() + val.lower()] + scM[0][-1]
        p_yesno = transD[last.lower() + val.upper()] + scM[1][-1]
        p_yesyes = transD[last.lower() + val.lower()] + scM[1][-1]

        scM[0].append(np.logaddexp(p_nono, p_yesno))
        if p_nono > p_yesno:
            btM[0].append(0) # previous is no island
        else:
            btM[0].append(1) # previous is island


        scM[1].append(np.logaddexp(p_noyes, p_yesyes))
        if p_noyes > p_yesyes:
            btM[1].append(0)
        else:
            btM[1].append(1)
    return scM, btM

def backward(seq, transD):
    ''' Takes sequence seq and matrix of transition probabilities transD, uses backward algorithm to fill in a score table and backtracking table, returns those two tables'''
    scM = [
        [math.log(1)],
        [math.log(1)]
    ]
    btM = [[None], [None]]
    i = len(seq)-2
    while i >= 0:
        val = seq[i]
        next = seq[i + 1]

        p_nono = transD[val.upper() + next.upper()] + scM[0][0]
        p_noyes = transD[val.upper() + next.lower()] + scM[0][0]
        p_yesno = transD[val.lower() + next.upper()] + scM[1][0]
        p_yesyes = transD[val.lower() + next.lower()] + scM[1][0]

        scM[0].insert(0,np.logaddexp(p_nono, p_noyes))
        if p_nono > p_noyes:
            btM[0].insert(0, 0) # next is no island
        else:
            btM[0].insert(0, 1) # next is island

        scM[1].insert(0,np.logaddexp(p_yesno, p_yesyes))
        if p_yesno > p_yesyes:
            btM[1].insert(0, 0)
        else:
            btM[1].insert(0, 1)
        i -= 1
    return scM, btM


def bt(seq, scM, btM):
    sequence = ''
    prev = None
    if (scM[0][0] > scM[1][0]):
        sequence += seq[0].upper()
        prev = btM[0][0]
    else:
        sequence += seq[0].lower()
        prev = btM[1][0]
    for i in range(0, len(seq) - 1, 1): #change to 1 if it doesnt works
        if prev == 0:
            sequence += seq[i].upper()
            prev = btM[0][i]
        else:
            sequence += seq[i].lower()
            prev = btM[1][i]
    return sequence[::-1]


def runExample():
    """Wrapper to run the provided cpg example."""
    ts="AAGCAGTA"
    states = ["A","C","G","T","a","c","g","t"]
    
    # calculate transition matrix from using A solution for training
    Asolution=fasta.load("A-cpgSolution.fa")[0][1]
    cpgTransD,cpgCountD=context([Asolution],1,states,1)
    cpgTransD = logDictValues(cpgTransD)
    for k, v in cpgTransD.items():
        print(f'Pair {k} Val {v}')
    tsScM,tsbtM=backward(ts.upper(),cpgTransD)
    print(tsScM)
    print(tsbtM)

## Main 

if __name__ == "__main__":
    runExample()

#     if len(sys.argv) != 3:
#         sys.stderr.write("""
#         Usage: python testSeq.fa outputPredictSeq.fa

# """)
#         sys.exit(-1)

    # testSeqFN = sys.argv[1]
    # outFN = sys.argv[2]

    # ## Load sequences
    # testSeq = fasta.load(testSeqFN)[0][1]
    # # write prediction (in form of sequence predictSeq, which has
    # # the states as upper and lower case) to file. You will want to
    # # comment out these lines until your code actually produces
    # # predictSeq.
    # f = open(outFN, 'w')
    # f.write('>predictSeq\n' + predictSeq + '\n')
    # f.close()