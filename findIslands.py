import math,numpy,random,sys
import fasta



def viterbi(seq, transD):
    ''' Takes sequence seq and matrix of transition probabilities transD, uses viterbi algorithm to fill in a score table and backtracking table, returns those two tables'''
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

        if p_nono > p_yesno:
            scM[0].append(p_nono)
            btM[0].append(0)  # previous is no island
        else:
            scM[0].append(p_yesno)
            btM[0].append(1)  # previous is island

        if p_noyes > p_yesyes:
            scM[1].append(p_noyes)
            btM[1].append(0)
        else:
            scM[1].append(p_yesyes)
            btM[1].append(1)
    return scM, btM


def bt0(seq, scM, btM):
    sequence = ''
    last = None
    if (scM[0][-1] > scM[1][-1]):
        sequence += seq[-1].upper()
        last = btM[0][-1]
    else:
        sequence += seq[-1].lower()
        last = btM[1][-1]
    for i in range(len(seq) - 2, -1, -1):
        if last == 0:
            sequence = seq[i].upper() + sequence
            last = btM[0][i]
        else:
            sequence = seq[i].lower() + sequence
            last = btM[1][i]
    return sequence


def bt1(seq, scM, btM):
    '''returns string of most probable series of states by going backwards through scM and btM'''
    i = len(seq)
    states = ''
    on_island = None
    if scM[0][-1] > scM[1][-1]:
        states = states + seq[-1].upper()
        on_island = 0
    else:
        states = states + seq[-1].lower()
        on_island = 1
    i -= 1
    while i > 0:
        if on_island == 1:
            check_index = 1
        else:
            check_index = 0
        if btM[check_index][i]:
            states = seq[i].lower() + states
            on_island = btM[check_index][i]
        else:
            states = seq[i].upper() + states
            on_island = btM[check_index][i]
        i -= 1
    return states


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

    if len(sys.argv) !=3:
        sys.stderr.write("""
        Usage: python testSeq.fa outputPredictSeq.fa

""")
        sys.exit(-1)

    testSeqFN = sys.argv[1]
    outFN = sys.argv[2]

    ## Load sequences
    testSeq=fasta.load(testSeqFN)[0][1]
    # write prediction (in form of sequence predictSeq, which has
    # the states as upper and lower case) to file. You will want to
    # comment out these lines until your code actually produces
    # predictSeq.
    f=open(outFN,'w')
    f.write('>predictSeq\n'+predictSeq+'\n')
    f.close()
