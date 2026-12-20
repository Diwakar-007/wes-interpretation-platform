# CNV calling: validation on GIAB exomes

ExomeDepth 1.1.16 on MANE Select coding exons (±10 bp), Agilent SureSelect v5 exomes from one HiSeq 2500 lane (Oslo University Hospital): HG002, HG003, HG004 (HG002's parents) and HG005, all downsampled to the same read count and processed by this pipeline (GRCh38). Each sample is called against the other three (leave-one-out); chrX only against same-sex references (HG004, the only female, gets no chrX calls). Produced by `validation/cnv/03_validate.sh`.

## Calls per sample

| Sample | Sex | References chosen (autosomes) | Correlation autosomes | chrX | Deletions | Duplications | Median exons | Single-exon |
|---|---|---|---|---|---|---|---|---|
| HG002 | Male | HG004, HG005, HG003 | 0.9958 | 0.9926 | 47 | 117 | 5 | 19 |
| HG003 | Male | HG005, HG002, HG004 | 0.9955 | 0.9932 | 49 | 58 | 3 | 28 |
| HG004 | Female | HG002, HG005, HG003 | 0.9952 | not called | 47 | 44 | 5 | 15 |
| HG005 | Male | HG003, HG002, HG004 | 0.9951 | 0.9927 | 83 | 55 | 3 | 37 |

## Inheritance check (HG002 vs its parents)

Of HG002's 158 autosomal calls, 30 (19%) overlap a call of the same type in a parent (HG003 14, HG004 19); 9 (6%) overlap one in the unrelated HG005, the background expected from common CNVs. A germline CNV in HG002 must come from a parent (de novo CNVs are rare), so calls seen in neither parent are mostly false positives or inherited CNVs missed in the parent. With a three-sample panel that contains the parents, an inherited CNV also lowers the expected depth when the carrier parent is chosen as a reference, so this is a conservative check.

| HG002 call | Type | Exons | Ratio | BF | Genes | HG003 | HG004 | HG005 |
|---|---|---|---|---|---|---|---|---|
| chr11:61017469-61246155 | duplication | 41 | 1.37 | 74.1 | CD5, CD6, PGA3, PGA4, PGA5, VPS37C |  |  |  |
| chr15:21439481-21652892 | deletion | 3 | 0.466 | 58.7 | OR4M2B, OR4N4C, POTEB3 |  |  |  |
| chr12:11091293-11092239 | deletion | 1 | 0.139 | 56.7 | TAS2R43 |  |  |  |
| chr19:54220145-54222792 | deletion | 6 | 0.354 | 47 | LILRB3 |  |  |  |
| chr5:140848486-140858446 | deletion | 2 | 0.596 | 42.6 | PCDHA10, PCDHA9 | yes |  |  |
| chr1:109687864-109693302 | duplication | 8 | 1.82 | 39.5 | GSTM1 | yes |  |  |
| chr11:59942837-60040533 | duplication | 15 | 1.67 | 38.4 | OOSP1, OOSP2, OOSP4A, OOSP4B |  |  |  |
| chr11:64740938-64766165 | duplication | 25 | 1.26 | 37.6 | PYGM, RASGRP2, SF1 |  |  |  |
| chr11:89875600-90041557 | duplication | 25 | 1.76 | 34.8 | TRIM49C, TRIM49D1, TRIM49D2, TRIM64, TRIM64B |  |  |  |
| chr14:19747396-19936609 | duplication | 6 | 1.24 | 34.8 | OR4K1, OR4K2, OR4K5, OR4M1, OR4N2, OR4Q3 |  | yes |  |
| chr11:61810741-61906694 | duplication | 35 | 1.22 | 34.2 | FADS1, FADS2, FADS3, RAB3IL1 |  |  |  |
| chr7:102496459-102611152 | deletion | 47 | 0.506 | 33.1 | POLR2J3, RASA4, RASA4B, SPDYE2, UPK3BL2 |  | yes |  |
| chr7:143132107-143184442 | deletion | 5 | 0.594 | 32.2 | PIP, TAS2R39 |  | yes |  |
| chr11:4954765-4955723 | deletion | 1 | 0.412 | 31.5 | OR51A2 |  | yes |  |
| chr16:28391742-28392152 | deletion | 2 | 0.06 | 31.2 | EIF3CL |  |  |  |
| chr6:32637449-32666617 | duplication | 9 | 1.58 | 29.4 | HLA-DQA1, HLA-DQB1 |  | yes |  |
| chr11:62678485-62721952 | duplication | 24 | 1.23 | 29.3 | BSCL2, GNG3, HNRNPUL2, LRRN4CL, UBXN1 |  |  |  |
| chr4:69280491-69294816 | deletion | 6 | 0.578 | 27.1 | UGT2B28 |  | yes |  |
| chr11:64343768-64370736 | duplication | 31 | 1.22 | 26.2 | CCDC88B, RPS6KA4 |  |  |  |
| chr7:5900274-5910126 | deletion | 7 | 0.625 | 25.1 | CCZ1 |  |  | yes |
| chr19:54240264-54242761 | duplication | 6 | 1.37 | 21.4 | LILRA6 |  |  |  |
| chr7:100734159-100738623 | deletion | 6 | 0.622 | 21.1 | ZAN | yes |  |  |
| chr1:120784964-120793827 | duplication | 5 | 1.36 | 20.9 | NBPF26, NOTCH2NLR |  | yes |  |
| chr7:6811942-6823370 | duplication | 6 | 1.36 | 20.9 | CCZ1B |  |  | yes |
| chr11:46372951-46382471 | duplication | 20 | 1.25 | 20.8 | DGKZ, MDK |  |  |  |
| chr21:44108974-44133848 | deletion | 21 | 0.011 | 20.5 | GATD3, PWP2 |  | yes | yes |
| chr17:46555142-46693931 | duplication | 17 | 1.52 | 20.3 | ARL17A, LRRC37A2, NSF |  |  |  |
| chr10:122585261-122594538 | duplication | 8 | 1.37 | 20 | DMBT1 | yes | yes |  |
| chr17:46337286-46337578 | deletion | 2 | 0.17 | 18.7 | LRRC37A |  | yes |  |
| chr11:58528033-58611748 | duplication | 14 | 1.28 | 18.2 | LPXN, ZFP91 |  |  |  |
| chr2:232408257-232408848 | deletion | 3 | 0.45 | 17.9 | ALPG |  |  |  |
| chr11:64318206-64342690 | duplication | 16 | 1.24 | 17 | CCDC88B, PRDX5 |  |  |  |
| chr11:64690395-64730204 | duplication | 8 | 1.32 | 16.8 | NRXN2, RASGRP2 |  |  |  |
| chr1:161544691-161549041 | deletion | 3 | 0.659 | 16.7 | FCGR3A |  |  |  |
| chr19:43197987-43258466 | deletion | 5 | 0.664 | 16.5 | PSG4, PSG9 |  | yes |  |
| chr11:62614611-62633524 | duplication | 25 | 1.2 | 16.4 | B3GAT3, GANAB, ROM1 |  |  |  |
| chr8:7450706-7541887 | duplication | 16 | 1.32 | 16.1 | DEFB104B, DEFB105B, DEFB106B, DEFB107B, PRR23D1, SPAG11B |  |  |  |
| chr11:64592769-64601558 | duplication | 9 | 1.28 | 16 | SLC22A12 |  |  |  |
| chr5:716801-766929 | deletion | 10 | 0.727 | 15.8 | ZDHHC11B | yes |  | yes |
| chr11:60875119-60906392 | duplication | 18 | 1.22 | 15.3 | PRPF19, ZP1 |  |  |  |

(118 lower-BF calls not listed.)

## Known common CNV genes

Genes with well-known common deletion/duplication polymorphisms (UGT2B17, GSTM1, LCE3B/C, APOBEC3B, ...). Calls here are expected in healthy people and are a sanity check that real CNVs are found.

| Sample | Gene(s) | Type | Ratio | Exons |
|---|---|---|---|---|
| HG002 | GSTM1 | duplication | 1.82 | 8 |
| HG002 | FCGR3B | duplication | 1.32 | 2 |
| HG002 | CFHR1, CFHR3 | deletion | 0.699 | 7 |
| HG002 | UGT2B28 | deletion | 0.578 | 6 |
| HG002 | OR51A2 | deletion | 0.412 | 1 |
| HG002 | APOBEC3B | duplication | 1.31 | 6 |
| HG003 | GSTM1 | duplication | 1.87 | 8 |
| HG003 | FCGR3B | duplication | 1.57 | 1 |
| HG003 | CFHR1, CFHR3 | deletion | 0.117 | 12 |
| HG003 | UGT2B17 | duplication | 2.55 | 6 |
| HG003 | UGT2B28 | duplication | 1.35 | 6 |
| HG003 | LPA | duplication | 2.48 | 2 |
| HG003 | OR51A2 | duplication | 1.57 | 1 |
| HG003 | APOBEC3B | duplication | 1.4 | 7 |
| HG004 | RHD | deletion | 0.606 | 10 |
| HG004 | GSTM1 | deletion | 0.114 | 8 |
| HG004 | LCE3B, LCE3C | duplication | 1.9 | 2 |
| HG004 | CFHR1, CFHR3 | duplication | 1.58 | 12 |
| HG004 | UGT2B17 | deletion | 0.104 | 6 |
| HG004 | UGT2B28 | deletion | 0.686 | 6 |
| HG004 | LPA | deletion | 0.323 | 2 |
| HG004 | OR51A2 | deletion | 0.361 | 1 |
| HG004 | APOBEC3B | duplication | 1.32 | 10 |
| HG005 | GSTM1 | deletion | 0.155 | 8 |
| HG005 | LCE3B, LCE3C | deletion | 0.119 | 2 |
| HG005 | FCGR3B | deletion | 0.182 | 1 |
| HG005 | CFHR3 | duplication | 1.6 | 4 |
| HG005 | CFHR1, CFHR3 | duplication | 1.58 | 7 |
| HG005 | UGT2B17 | deletion | 0.078 | 6 |
| HG005 | UGT2B28 | duplication | 1.39 | 6 |
| HG005 | LPA | deletion | 0.1 | 4 |
| HG005 | OR51A2 | duplication | 1.65 | 1 |
| HG005 | SIGLEC14 | deletion | 0.606 | 4 |
| HG005 | APOBEC3B | deletion | 0.054 | 8 |

## Simulated CNVs

Heterozygous deletions (each read kept with probability 0.5) and duplications (+50% reads, binomial) of 1, 2, 3 or 5 consecutive coding exons of one gene, 100 per scenario, planted in HG002's real exon counts outside its own calls (`simulate.R`). Detected = a call of the same type overlapping the event; exact = the call covers exactly the planted exons. Extra calls = calls overlapping neither a planted event nor one of HG002's own calls.

| Scenario | Events | Detected | Sensitivity | Exact | Low coverage (bottom third) | High coverage (top third) | Extra calls |
|---|---|---|---|---|---|---|---|
| del1 | 100 | 45 | 45% | 44% | 20% | 79% | 0 |
| del2 | 100 | 81 | 81% | 79% | 50% | 100% | 0 |
| del3 | 100 | 94 | 94% | 87% | 88% | 100% | 0 |
| del5 | 100 | 98 | 98% | 91% | 97% | 97% | 0 |
| dup1 | 100 | 24 | 24% | 19% | 0% | 50% | 0 |
| dup2 | 100 | 56 | 56% | 49% | 15% | 91% | 0 |
| dup3 | 100 | 73 | 73% | 57% | 38% | 100% | 0 |
| dup5 | 100 | 94 | 94% | 62% | 85% | 100% | 1 |

## Classification of HG002's calls

Uncertain significance: 164

| CNV | Genes | Copy number | Class | Evidence | Flags |
|---|---|---|---|---|---|
| chr7:100734159-100738623 deletion | ZAN:5' end | 1 (expected 2) | Uncertain significance |  | ZAN also carries c.6980-21_6980-18del (Uncertain significance, 0/1) elsewhere in the gene |
| chr19:54751639-54752526 deletion | KIR2DL3:3' end | 1 (expected 2) | Uncertain significance |  | KIR2DL3 also carries chr19-54736091-G-A (Uncertain significance, 0/1) elsewhere in the gene; KIR2DL3 also carries chr19-54736094-TA-T (Uncertain significance, 0/1) elsewhere in the gene; KIR2DL3 also… |
| chr12:11091293-11092239 deletion | TAS2R43:complete | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr11:4954765-4955723 deletion | OR51A2:complete | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr1:161544691-161549041 deletion | FCGR3A:intragenic | 1 (expected 2) | Uncertain significance |  | heterozygous deletion of FCGR3A, a recessive disease gene: look for a second variant |
| chr5:148174224-148174380 deletion | SPINK14:intragenic | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr1:69027-70015 deletion | OR4F5:last exon | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr17:46330440-46331991 deletion | LRRC37A:intragenic | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr11:1956246-1956427 deletion | MRPL23:last exon | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr8:7860636-7860840 deletion | SPAG11A:last exon | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr12:52472056-52472290 duplication | KRT6C:intragenic | 3 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr15:22094512-22095479 deletion | OR4N4:complete | 0 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr1:108226669-108226903 deletion | NBPF4:intragenic | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr11:61776312-61779580 duplication | MYRF:intragenic | 3 (expected 2) | Uncertain significance |  | intragenic duplication inside MYRF (ClinGen HI 3) may disrupt the gene if in tandem (Riggs 2I): not scored |
| chrX:135906401-135906561 duplication | SAGE1:intragenic | 2 (expected 1) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr19:53014081-53015531 deletion | ERVV-1:complete | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr4:71486938-71487028 deletion | SLC4A4:intragenic | 1 (expected 2) | Uncertain significance | 2H (0.15): SLC4A4 is predicted haploinsufficient (gnomAD LOEUF 0.33 < 0.35) | heterozygous deletion of SLC4A4, a recessive disease gene: look for a second variant |
| chr1:25408673-25408879 deletion | RHCE:intragenic | 1 (expected 2) | Uncertain significance |  | heterozygous deletion of RHCE, a recessive disease gene: look for a second variant; single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr17:36212487-36212576 deletion | CCL4L2:last exon | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr6:29945224-29945291 deletion | HLA-A:intragenic | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr1:201414508-201414659 deletion | TNNI1:intragenic | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr11:48136029-48136306 duplication | PTPRJ:intragenic | 3 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr20:1578328-1578704 deletion | SIRPB1:intragenic | 1 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
| chr11:18933809-18934794 duplication | MRGPRX1:complete | 3 (expected 2) | Uncertain significance |  | single-exon call: lower confidence, confirm by an orthogonal method (MLPA, qPCR) |
