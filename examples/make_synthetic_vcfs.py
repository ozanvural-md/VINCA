#!/usr/bin/env python3
"""Writes the two synthetic example VCFs: public ClinVar GRCh37 pathogenic variants (release 2026-08-16)
with INVENTED genotypes. They do not describe any real person."""
V = {  # (chrom, pos, ref, alt): gene + ClinVar molecular consequence
 ("1","76194127","TAC","T"):"ACADM frameshift", ("1","76190473","A","T"):"ACADM missense",
 ("2","166152336","G","A"):"SCN2A missense", ("2","166152340","C","T"):"SCN2A nonsense",
 ("2","200137074","C","A"):"SATB2 nonsense", ("6","157099578","A","AC"):"ARID1B frameshift",
 ("6","157099823","C","T"):"ARID1B nonsense", ("7","117120151","GC","G"):"CFTR frameshift",
 ("7","117120152","C","T"):"CFTR nonsense", ("8","61654016","CTT","C"):"CHD7 frameshift",
 ("8","61693988","A","G"):"CHD7 missense", ("12","49415846","G","A"):"KMT2D nonsense",
 ("12","49415909","T","C"):"KMT2D missense", ("12","103232972","G","T"):"PAH missense",
 ("12","103234222","A","T"):"PAH nonsense", ("12","103234245","TG","T"):"PAH frameshift",
 ("20","62038311","C","A"):"KCNQ2 nonsense", ("20","62038469","G","A"):"KCNQ2 missense",
 ("X","31164474","G","A"):"DMD nonsense", ("X","31165463","TC","T"):"DMD frameshift",
 ("X","31198554","C","T"):"DMD missense", ("X","38211950","A","T"):"OTC missense",
 ("X","38211975","TAAAC","T"):"OTC frameshift", ("X","38212016","C","T"):"OTC nonsense",
}
FEMALE = {"KMT2D nonsense":"0/1","ARID1B nonsense":"0/1","SATB2 nonsense":"0/1","CHD7 frameshift":"0/1",
          "SCN2A missense":"0/1","KCNQ2 missense":"0/1","KMT2D missense":"0/1","PAH nonsense":"1/1",
          "ACADM frameshift":"1/1","CFTR nonsense":"1/1","ACADM missense":"1/1",
          "DMD missense":"0/1","OTC nonsense":"0/1","DMD frameshift":"0/1"}
MALE = {"ARID1B frameshift":"0/1","KCNQ2 nonsense":"0/1","SCN2A nonsense":"0/1","CHD7 missense":"0/1",
        "PAH frameshift":"1/1","CFTR frameshift":"1/1","PAH missense":"1/1",
        "DMD nonsense":"1/1","OTC frameshift":"1/1","OTC missense":"1/1"}
LEN = {"1":249250621,"2":243199373,"6":171115067,"7":159138663,"8":146364022,"12":133851895,"20":63025520,"X":155270560}
CHR = [str(i) for i in range(1, 23)] + ["X", "Y"]


def order(k):
    return (CHR.index(k[0]), int(k[1]))


for name, gts in (("synthetic_female", FEMALE), ("synthetic_male", MALE)):
    with open(f"{name}.vcf", "w") as o:
        o.write("##fileformat=VCFv4.2\n##reference=GRCh37\n")
        for c, l in LEN.items():
            o.write(f"##contig=<ID={c},length={l}>\n")
        o.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        o.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        o.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        o.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        o.write("##comment=SYNTHETIC: public ClinVar GRCh37 variants with invented genotypes. Not a real person.\n")
        o.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name.upper()}\n")
        n = 0
        for k in sorted(V, key=order):
            g = gts.get(V[k])
            if not g:
                continue
            ad, dp = ("20,18", "38") if g == "0/1" else ("0,35", "35")
            o.write(f"{k[0]}\t{k[1]}\t.\t{k[2]}\t{k[3]}\t500\tPASS\t.\tGT:AD:DP\t{g}:{ad}:{dp}\n")
            n += 1
    print(name, n, "variants")
