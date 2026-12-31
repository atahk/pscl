"""ENEM 2023 humanities, scored 0/1: up to a million people in random order.
  python3 -I prep_enem.py microdados_enem_2023.zip out.bin
Source: https://download.inep.gov.br/microdados/microdados_enem_2023.zip (INEP).
Keeps people present for the test whose booklet has the most common set of 45 items (the main
application). Blank or double-marked answers are scored wrong, as a wrong answer is.
out.bin: one byte per answer, person by person; out.bin.txt: people, items, item codes."""
import collections, csv, io, random, sys, zipfile
z = zipfile.ZipFile(sys.argv[1]); names = z.namelist()
def table(part):
    f = [n for n in names if part in n.split("/")[-1].upper() and n.lower().endswith(".csv")]; assert len(f) == 1, f
    return csv.reader(io.TextIOWrapper(z.open(f[0]), "latin-1"), delimiter=";")
t = table("ITENS_PROVA"); h = next(t); c = {k: h.index(k) for k in ("CO_POSICAO", "SG_AREA", "CO_ITEM", "TX_GABARITO", "CO_PROVA")}
key = collections.defaultdict(list)
for r in t:
    if r[c["SG_AREA"]] == "CH": key[r[c["CO_PROVA"]]].append((int(r[c["CO_POSICAO"]]), r[c["CO_ITEM"]], r[c["TX_GABARITO"]]))
key = {p: sorted(v) for p, v in key.items() if len(v) == 45 and len({i for _, i, _ in v}) == 45}
t = table("MICRODADOS_ENEM"); h = next(t)
P, Q, R, G = (h.index(k) for k in ("TP_PRESENCA_CH", "CO_PROVA_CH", "TX_RESPOSTAS_CH", "TX_GABARITO_CH"))
people = collections.defaultdict(list); n = present = badkey = 0
for r in t:
    n += 1
    if r[P] != "1": continue
    present += 1; k = key.get(r[Q])
    if k is None or len(r[R]) != 45: continue
    if r[G] != "".join(g for _, _, g in k): badkey += 1; continue      # the two answer keys must agree
    people[r[Q]].append(r[R])
sets = collections.Counter()
for p, v in people.items(): sets[frozenset(i for _, i, _ in key[p])] += len(v)
print("rows", n, "present", present, "answer keys differ", badkey, "item sets", sets.most_common(5) and [s for _, s in sets.most_common(5)])
main = sets.most_common(1)[0][0]; gab = {i: g for p in people if set(main) == {i for _, i, _ in key[p]} for _, i, g in key[p]}
items = sorted(i for i in main if gab[i] in "ABCDE"); print("items kept", len(items), "booklets", [p for p in people if set(main) == {i for _, i, _ in key[p]}])
rows = [(p, s) for p, v in people.items() if set(main) == {i for _, i, _ in key[p]} for s in v]
random.seed(20231105); random.shuffle(rows); rows = rows[:1000000]
order = {p: [({i: q for q, (_, i, _) in enumerate(key[p])}[i], gab[i]) for i in items] for p in {p for p, _ in rows}}
with open(sys.argv[2], "wb") as f:
    for p, s in rows: f.write(bytes(s[q] == g for q, g in order[p]))
open(sys.argv[2] + ".txt", "w").write(" ".join([str(len(rows)), str(len(items))] + items))
