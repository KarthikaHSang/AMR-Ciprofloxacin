import pandas as pd
pd.set_option("display.width", 200)
pd.set_option("display.max_columns", None)

FILE = "data/raw/ecoli_ciprofloxacin_lab_batch01.csv"
ID, PHENO, METHOD, VALUE = "Genome ID", "Resistant Phenotype", "Laboratory Typing Method", "Measurement Value"
SIGN, STANDARD, YEAR, STUDY = "Measurement Sign", "Testing Standard", "Testing Standard Year", "PubMed"


def section(title):
    print(f"\n===== {title}  =====")

df = pd.read_csv(FILE, dtype=str) #dtype=str keeps IDs like 562.10 as text instead of float

names = [ID, PHENO, METHOD, VALUE, SIGN, STANDARD, YEAR, STUDY]
missing = [c for c in names if c not in df.columns]
if missing:
    raise SystemExit(f"These names don't match the file: {missing}\nColumns are: {df.columns.tolist()}")

section("SIZE")
print("rows:", len(df), "| columns:", df.shape[1])
print(df.columns.tolist())
print("unique genomes:", df[ID].nunique())
print("exact duplicate rows:", df.duplicated().sum())

section("LABELS")
print(df[PHENO].value_counts(dropna=False))
print("MIC but no phenotype:", (df[PHENO].isna() & df[VALUE].notna()).sum())
rows_per_genome = df.groupby(ID).size()
print("genomes with more than 1 row:", (rows_per_genome > 1).sum())
labels = df.dropna(subset=[PHENO]).groupby(ID)[PHENO].nunique()
print("genomes with conflicting labels:", (labels > 1).sum())

section("EVIDENCE, METHOD, STANDARD, YEAR, SIGN")
for col in ["Evidence", METHOD, STANDARD, SIGN]:
    print(df[col].value_counts(dropna=False), "\n")
print(df[YEAR].value_counts(dropna=False).sort_index())

section("MIC VALUES")
mic = pd.to_numeric(df[VALUE], errors="coerce")  # bad values become NaN, not an error
print("rows with a numeric MIC:", mic.notna().sum())
print("failed to convert:", (df[VALUE].notna() & mic.isna()).sum())
print(mic.value_counts().sort_index().to_string())
odd = df[mic == 1_000_000]
print("\nrows with MIC = 1,000,000:", len(odd))
print(odd[[ID, PHENO, SIGN, METHOD, STUDY]].head(10))
print(odd[STUDY].value_counts(dropna=False).head())

#checking the units 
UNIT = "Measurement Unit"
print(df[UNIT].value_counts(dropna=False))
print(pd.crosstab(df[METHOD].fillna("no method"), df[UNIT].fillna("no unit")))
for v in [0.25, 4]:
    print(v, "has sign:", df[mic == v][SIGN].value_counts(dropna=False).to_dict())
print("1,000,000 rows, unit:", odd[UNIT].value_counts(dropna=False).to_dict())

section("STUDIES")
print("distinct studies:", df[STUDY].nunique())
print("rows with no study:", df[STUDY].isna().sum())
print(df[STUDY].value_counts().head(10))

section("MISSING VALUES BY COLUMN")
print(df.isna().mean().sort_values(ascending=False).round(2))

clear = df[df[PHENO].isin(["Susceptible", "Intermediate", "Resistant"])
           & df[METHOD].isin(["MIC", "Broth dilution"])
           & mic.notna() & (mic < 1_000_000)].copy()
clear["mic"] = mic
clear["sign"] = clear[SIGN].fillna("exact")
clear[STUDY] = clear[STUDY].fillna("unknown")      # keeps the 3,504 no-study rows as one group

for s in clear[STUDY].value_counts().head(5).index:
    sub = clear[clear[STUDY] == s]
    print("\nstudy", s, "| rows:", len(sub), "| standards:", sub[STANDARD].value_counts(dropna=False).head(3).to_dict())
    sub = sub[sub["mic"].between(0.125, 4)]
    print(pd.crosstab([sub["sign"], sub["mic"]], sub[PHENO]))


disk = df[(df[METHOD] == "Disk diffusion") & mic.notna()]
dil  = df[df[METHOD].isin(["MIC", "Broth dilution"]) & mic.notna()]
between = ((mic > 16) & (mic < 32)) | ((mic > 32) & (mic < 64))
print("\nZONE TEST | disk rows:", len(disk), "share between dilution steps:", round(between[disk.index].mean(), 2),
      "| MIC/broth rows:", len(dil), "share:", round(between[dil.index].mean(), 3))

print("\nUNLABELLED ROWS BY METHOD")
print(df[df[PHENO].isna()][METHOD].value_counts(dropna=False))

labelled = df[df[PHENO].isin(["Susceptible", "Resistant"])]
print("\nlab-labelled S/R rows:", len(labelled), "| with MIC 0.5 to 2:", mic[labelled.index].between(0.5, 2).sum())

lab = df.dropna(subset=[PHENO])
n_labels = lab.groupby(ID)[PHENO].nunique()
conf = lab[lab[ID].isin(n_labels[n_labels > 1].index)]
print("\nCONFLICT TYPES")
print(conf.groupby(ID)[PHENO].agg(lambda s: " / ".join(sorted(set(s)))).value_counts())

for sid in ["38219757", "32780112"]:
    s = df[df[STUDY] == sid]
    print("\nstudy", sid)
    print(pd.crosstab(s[METHOD].fillna("no method"), s[PHENO].fillna("no label")))