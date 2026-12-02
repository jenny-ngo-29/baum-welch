import math, numpy, random, sys
import fasta


def viterbi(seq, transD):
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

        scM[0].append(p_nono + p_yesno)
        if p_nono > p_yesno:
            btM[0].append(0) # previous is no island
        else:
            btM[0].append(1) # previous is island


        scM[1].append(p_noyes + p_yesyes)
        if p_noyes > p_yesyes:
            btM[1].append(0)
        else:
            btM[1].append(1)

        # if p_nono > p_yesno:
        #     scM[0].append(p_nono)
        #     btM[0].append(0)  # previous is no island
        # else:
        #     scM[0].append(p_yesno)
        #     btM[0].append(1)  # previous is island
        #
        # if p_noyes > p_yesyes:
        #     scM[1].append(p_noyes)
        #     btM[1].append(0)
        # else:
        #     scM[1].append(p_yesyes)
        #     btM[1].append(1)
    return scM, btM


def bt(seq, scM, btM):
    sequence = ''
    prev = None
    if (scM[0][-1] > scM[1][-1]):
        sequence += seq[-1].upper()
        prev = btM[0][-1]
    else:
        sequence += seq[-1].lower()
        prev = btM[1][-1]
    for i in range(len(seq) - 2, -1, -1):
        if prev == 0:
            sequence += seq[i].upper()
            prev = btM[0][i]
        else:
            sequence += seq[i].lower()
            prev = btM[1][i]
    return sequence[::-1]


## Main

if __name__ == "__main__":

    if len(sys.argv) != 3:
        sys.stderr.write("""
        Usage: python testSeq.fa outputPredictSeq.fa

""")
        sys.exit(-1)

    testSeqFN = sys.argv[1]
    outFN = sys.argv[2]

    ## Load sequences
    testSeq = fasta.load(testSeqFN)[0][1]
    # write prediction (in form of sequence predictSeq, which has
    # the states as upper and lower case) to file. You will want to
    # comment out these lines until your code actually produces
    # predictSeq.
    f = open(outFN, 'w')
    f.write('>predictSeq\n' + predictSeq + '\n')
    f.close()
