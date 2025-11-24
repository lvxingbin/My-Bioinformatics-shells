import sys
o=open(sys.argv[2],"w")


o.write("gene_id\tsample_1\tsample_2\tvalue_1\tvalue_2\tlog2(fold_change)\tp_value\tq_value\n")
for i in open(sys.argv[1]):
        i=i.strip()
        if i.startswith("test_id"):continue
        t=i.split("\t")
        if float(t[9]) >= 0.58 and float(t[-2]) <=0.05 and t[-1] =="yes":
                xx="\t".join([t[2],t[4],t[5],t[7],t[8],t[9],t[-3],t[-2],"Up"])

        elif float(t[9]) <= -0.58 and float(t[-2]) <=0.05 and t[-1] == "yes":
                xx="\t".join([t[2],t[4],t[5],t[7],t[8],t[9],t[-3],t[-2],"Down"])
        else:
                xx="\t".join([t[2],t[4],t[5],t[7],t[8],t[9],t[-3],t[-2],"NS"])
        o.write(xx+"\n")