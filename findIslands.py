import math, random, sys
import fasta
import numpy as np
from context import *

def predictSeq(seq, transD = {}, oldEs = None, oldLL = float('-inf')):
    bases = ['A', 'C', 'G', 'T']
    island_bases = ['a', 'c', 'g', 't']

    if len(seq) == 0:
        return ""

    if transD == {}:
        # then initialize as and es
        for i in bases + island_bases:
            probs = np.random.random(8)
            probs /= np.sum(probs)
            for j, prob in zip(bases + island_bases, probs):
                transD[i + j] = math.log(prob)

        #     for j in bases + island_bases:
        #         transD[i + j] = math.log(np.random.random())
        # oldEs = np.zeros(shape=(4))# Without island A, C, G, T; Within island A, C, G, T
    # pseudocount initialization
    oldEs = {i + j: float('-inf') for i in bases + island_bases for j in bases + island_bases}
    
    f = forward(seq, transD)[0]
    b = backward(seq, transD)[0]
    oldLL = np.logaddexp(f[0][-1], f[1][-1])

    # print("oldLL:", oldLL)
    # print("forward:", f[0][:5], f[1][:5])
    # print("backward:", b[0][:5], b[1][:5])
    
    for first in bases + island_bases:
        for second in bases + island_bases:
            for i in range(len(seq)-1):

                if first.upper() != seq[i].upper() or second.upper()!= seq[i+1].upper():
                    continue

                if first in bases:
                    fi = f[0][i]
                else:
                    fi = f[1][i]
                if second in bases:
                    bl = b[0][i+1]
                else:
                    bl = b[1][i+1]

                oldEs[first + second] = np.logaddexp(oldEs[first + second],
                                                     fi + transD[first+second] + bl - oldLL)
    # get new LL
    newTransD = transD.copy()

    for first in bases + island_bases:
        sum = np.logaddexp.reduce([oldEs[first + second] for second in bases + island_bases])
        for second in bases + island_bases:
            newTransD[first + second] = oldEs[first + second] - sum
    
    f2 = forward(seq, newTransD)[0]
    newLL = np.logaddexp(f2[0][-1],f2[1][-1])

    # for k in bases + island_bases:
    #     for i in range(len(seq)):
    #         if(seq[i] != k):
    #             continue
    #         oldEs[bases.index(k)] = np.logaddexp(f[0][i], b[0][i]) 

    
    # newLL = max(vScm[0][len(seq)-1], vScm[1][len(seq)-1])
    # calculate the dp table
    # p is the sum of the last two
    # f and b iterate through
    if abs(newLL - oldLL) < 0.5:
        # return seq, transD
        vScm, vbt = viterbi(seq, transD)
        return newTransD, oldEs, newLL, forwardBt(seq, vScm, vbt)
    else:
        # print(f"New likelihood{newLL}")
        print(f"Difference in likelihoods{newLL - oldLL}")
        return predictSeq(seq, newTransD, oldEs, newLL)
    
def viterbi(seq,transD):
    tsScM = [[None]*len(seq) for _ in range(2)]
    tsbtM = [[None]*len(seq) for _ in range(2)]
    tsScM[0][0] = math.log(0.5)
    tsScM[1][0] = math.log(0.5)

    for i in range(1,len(seq)):
        prev = seq[i-1]
        curr = seq[i]
        transition = [prev.upper()+curr.upper(), prev.lower()+curr.upper(),
                    prev.upper()+curr.lower(), prev.lower()+curr.lower()]
        upperProbs = [tsScM[0][i-1]+transD[transition[0]], tsScM[1][i-1]+transD[transition[1]]]
        lowerProbs = [tsScM[0][i-1]+transD[transition[2]], tsScM[1][i-1]+transD[transition[3]]]
        tsScM[0][i] = max(upperProbs)
        tsScM[1][i] = max(lowerProbs)
        tsbtM[0][i] = upperProbs.index(max(upperProbs))
        tsbtM[1][i] = lowerProbs.index(max(lowerProbs))

    return tsScM, tsbtM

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
        p_noyes = transD[val.upper() + next.lower()] + scM[1][0]
        p_yesno = transD[val.lower() + next.upper()] + scM[0][0]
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

def backwardBt(seq, scM, btM):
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
    return sequence

def forwardBt(seq, scM, btM):
    sequence = ''
    prev = None
    if(scM[0][-1] > scM[1][-1]):
        sequence += seq[-1].upper()
        prev = btM[0][-1]
    else:
        sequence += seq[-1].lower()
        prev = btM[1][-1]
    for i in range(len(seq)-2, -1, -1):
        if prev == 0:
            sequence += seq[i].upper()
            prev = btM[0][i]
        else:
            sequence += seq[i].lower()
            prev = btM[1][i]
    return sequence[::-1] # reverse the string we built


def runExample():
    """Wrapper to run the provided cpg example."""
    ts="CACG"
    states = ["A","C","G","T","a","c","g","t"]
    cpgTransD = {'AA':'0.440',  'AC':'0.225',  'AG':'0.165',  'AT':'0.149',  'Aa':'0.011',  'Ac':'0.010',  'Ag':'0.001',  'At':'0.001',  'CA':'0.273',  'CC':'0.346',  'CG':'0.085',  'CT':'0.258',  'Ca':'0.010',  'Cc':'0.010',  'Cg':'0.009',  'Ct':'0.010',  'GA':'0.203',  'GC':'0.257',  'GG':'0.347',  'GT':'0.152',  'Ga':'0.010',  'Gc':'0.011',  'Gg':'0.011',  'Gt':'0.011', 'TA':'0.102',  'TC':'0.289',  'TG':'0.363',  'TT':'0.206',  'Ta':'0.009',  'Tc':'0.011',  'Tg':'0.009',  'Tt':'0.011','aA':'0.008',  'aC':'0.011',  'aG':'0.011',  'aT':'0.012',  'aa':'0.136',  'ac':'0.295',  'ag':'0.439',  'at':'0.090',  'cA':'0.011',  'cC':'0.008',  'cG':'0.011',  'cT':'0.011',  'ca':'0.173',  'cc':'0.376',  'cg':'0.255',  'ct':'0.156',  'gA':'0.001',  'gC':'0.003',  'gG':'0.013',  'gT':'0.009',  'ga':'0.052',  'gc':'0.342',  'gg':'0.464',  'gt':'0.116',  'tA':'0.010',  'tC':'0.009',  'tG':'0.009',  'tT':'0.011',  'ta':'0.059',  'tc':'0.369',  'tg':'0.507',  'tt':'0.025'}
    for k in cpgTransD.keys():
        cpgTransD[k] = float(cpgTransD[k])
    # calculate transition matrix from using A solution for training
    Asolution=fasta.load("A-cpgSolution.fa")[0][1]
    # cpgTransD,cpgCountD=context([Asolution],1,states,1)
    cpgTransD = logDictValues(cpgTransD)
    # for k, v in cpgTransD.items():
    #     print(f'Pair {k} Val {v}')
    btsScM,btsbtM=backward(ts,cpgTransD)
    # # for k, v in cpgTransD.items():
    # #         print(f'Pair {k} Val {v}')
    ftsScM,ftsbtM=forward(ts,cpgTransD)

    # print(backwardBt(ts, btsScM, btsbtM))
    # print(forwardBt(ts, ftsScM, ftsbtM))
    # print(bt(ts.upper(), ftsScM, btsScM))
    
    # print(tsScM)
    # print(tsbtM)
    # print(predictSeq(ts))

## Main 

if __name__ == "__main__":
    # runExample()

    if len(sys.argv) != 3:
        sys.stderr.write("""
        Usage: python testSeq.fa outputPredictSeq.fa

# """)
        sys.exit(-1)

    testSeqFN = sys.argv[1]
    outFN = sys.argv[2]

    ## Load sequences
    testSeq = fasta.load(testSeqFN)[0][1]
    # write prediction (in form of sequence predictSeq, which has
    # the states as upper and lower case) to file. You will want to
    # comment out these lines until your code actually produces
    # predictSeq.
    transD, oldEs, newLL, prediction = predictSeq(testSeq)

    f = open(outFN, 'w')
    f.write('>predictSeq\n' + prediction + '\n')
    f.close()