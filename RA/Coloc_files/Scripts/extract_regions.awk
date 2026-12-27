BEGIN { FS = OFS = "	";
chr[1]=1; start[1]=113334946; end[1]=114334946; out[1]="knva.cc/data/filtered/PTPN22_QTD000621.tsv";
chr[2]=2; start[2]=190579016; end[2]=191579016; out[2]="knva.cc/data/filtered/STAT4_QTD000621.tsv";
chr[3]=20; start[3]=45618343; end[3]=46618343; out[3]="knva.cc/data/filtered/CD40_QTD000621.tsv";
chr[4]=10; start[4]=5558762; end[4]=6558762; out[4]="knva.cc/data/filtered/IL2RA_QTD000621.tsv";
chr[5]=11; start[5]=118370448; end[5]=119370448; out[5]="knva.cc/data/filtered/CXCR5_QTD000621.tsv";
chr[6]=6; start[6]=137409252; end[6]=138409252; out[6]="knva.cc/data/filtered/TNFAIP3_QTD000621.tsv";
chr[7]=1; start[7]=153953788; end[7]=154953788; out[7]="knva.cc/data/filtered/IL6R_QTD000621.tsv";
chr[8]=2; start[8]=203374196; end[8]=204374196; out[8]="knva.cc/data/filtered/CTLA4_QTD000621.tsv";
}
NR == 1 { for (i=1; i<=8; i++) print $0 > out[i]; next }
{ for (i=1; i<=8; i++) if ($2 == chr[i] && $3 >= start[i] && $3 <= end[i]) print $0 >> out[i] }
END { for (i=1; i<=8; i++) close(out[i]) }
