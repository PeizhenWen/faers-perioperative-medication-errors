#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Analysis configuration: drug panel, synonyms, route/dose-form definitions and error-term sets.

Design:
- 02a extracts a superset: every raw field any downstream stage might need is captured in one pass,
  with error preferred terms caught by the broad BROAD_ERROR_PTS net and the raw PT retained.
- All scientific definitions (perioperative route breadth, error-category mutual exclusivity, the
  fatality estimand) live in 02b, so a change of definition does not require re-downloading.
- ERROR_TAXONOMY below is the extraction-stage coarse map only. The operative map used for every
  analysis is CLEAN_PT2CAT in 02b_analyze.py, which is anchored to MedDRA 29.0 (Supplementary
  Tables S21-S22). 02a additionally dumps unmatched candidate error PTs per quarter via
  CANDIDATE_ERROR_RE, for the MedDRA reconciliation reported in Supplementary Table S5.
"""
import re

# --- Perioperative high-alert drug panel (generic name -> pharmacological class) ---
DRUG_PANEL = {
    "rocuronium":"NMBA", "vecuronium":"NMBA", "cisatracurium":"NMBA",
    "succinylcholine":"NMBA", "atracurium":"NMBA",
    "bupivacaine":"LocalAnesthetic", "ropivacaine":"LocalAnesthetic", "lidocaine":"LocalAnesthetic",
    "sevoflurane":"InhaledAnesthetic", "desflurane":"InhaledAnesthetic", "isoflurane":"InhaledAnesthetic",
    "propofol":"IVAnesthetic", "etomidate":"IVAnesthetic", "ketamine":"IVAnesthetic", "midazolam":"IVAnesthetic",
    "sugammadex":"Reversal", "neostigmine":"Reversal",
    "norepinephrine":"Vasoactive", "phenylephrine":"Vasoactive", "ephedrine":"Vasoactive", "epinephrine":"Vasoactive",
    "fentanyl":"Opioid", "remifentanil":"Opioid", "sufentanil":"Opioid",
    "protamine":"OtherHighAlert", "tranexamic acid":"OtherHighAlert",
}

# Drug synonyms (active ingredient / brand), matched against prod_ai + drugname with \b word
# boundaries. The \b boundary is what stops ADRENALINE matching inside NORADRENALINE and
# EPINEPHRINE inside NOREPINEPHRINE; both cases are handled by the \b word-boundary alternation
# compiled as DRUG_RE in 02a_download_parse.py.
SYN = {
 "rocuronium":["ROCURONIUM","ZEMURON","ESMERON"], "vecuronium":["VECURONIUM","NORCURON"],
 "cisatracurium":["CISATRACURIUM","NIMBEX"], "succinylcholine":["SUCCINYLCHOLINE","SUXAMETHONIUM","ANECTINE","QUELICIN"],
 "atracurium":["ATRACURIUM","TRACRIUM"], "bupivacaine":["BUPIVACAINE","MARCAINE","SENSORCAINE","EXPAREL"],
 "ropivacaine":["ROPIVACAINE","NAROPIN"], "lidocaine":["LIDOCAINE","LIGNOCAINE","XYLOCAINE"],
 "sevoflurane":["SEVOFLURANE","ULTANE","SOJOURN"], "desflurane":["DESFLURANE","SUPRANE"],
 "isoflurane":["ISOFLURANE","FORANE","TERRELL"], "propofol":["PROPOFOL","DIPRIVAN"],
 "etomidate":["ETOMIDATE","AMIDATE"], "ketamine":["KETAMINE","KETALAR"], "midazolam":["MIDAZOLAM","VERSED"],
 "sugammadex":["SUGAMMADEX","BRIDION"], "neostigmine":["NEOSTIGMINE","BLOXIVERZ","PROSTIGMIN"],
 "norepinephrine":["NOREPINEPHRINE","NORADRENALINE","LEVOPHED"], "phenylephrine":["PHENYLEPHRINE","VAZCULEP"],
 "ephedrine":["EPHEDRINE","AKOVAZ","CORPHEDRA"], "epinephrine":["EPINEPHRINE","ADRENALINE","ADRENALIN"],
 "fentanyl":["FENTANYL","SUBLIMAZE"], "remifentanil":["REMIFENTANIL","ULTIVA"],
 "sufentanil":["SUFENTANIL","SUFENTA","DSUVIA"], "protamine":["PROTAMINE"],
 "tranexamic acid":["TRANEXAMIC","CYKLOKAPRON","LYSTEDA","TRANSAMIN"],
}

# --- Route / dose-form definitions (consumed by 02b to define "perioperative"; 02a captures
# without filtering). Matched as uppercase substrings of the FAERS route / dose_form fields. ---
PERIOP_ROUTES = [   # perioperative-compatible; retained by the narrow primary definition
    "INTRAVENOUS","EPIDURAL","INTRATHECAL","INTRASPINAL","PERINEURAL","INHALATION","RESPIRATORY",
    "INTRAMUSCULAR","SUBCUTANEOUS","INTRA-ARTERIAL","INTRAARTERIAL","INFILTRATION","REGIONAL",
    "INTRAOCULAR","INTRA-ARTICULAR","INTRAARTICULAR","PARENTERAL","BOLUS",
]
EXCLUDED_ROUTES = [ # clearly non-theatre; excluded by the narrow definition, kept by the broad one
    "TRANSDERMAL","TOPICAL","ORAL","BUCCAL","SUBLINGUAL","TRANSMUCOSAL","OPHTHALMIC","NASAL",
    "RECTAL","VAGINAL","CUTANEOUS","DENTAL","AURICULAR",
]
EXCLUDED_DOSE_FORMS = [  # declared at extraction; not consulted by perioperative_flag() in
                         # 02b_analyze.py (dose form is read affirmatively only)
    "PATCH","TABLET","CAPSULE","LOZENGE","FILM","CREAM","OINTMENT","GEL","SPRAY","EYE DROP",
    "SUPPOSITORY","GUM","PASTE","POWDER, FOR ORAL","SOLUTION, ORAL","LIQUID, ORAL",
]

# --- Medication-error preferred terms ---
# (A) Extraction-stage coarse four-way map. This is NOT the analysed taxonomy: 02b re-derives the
#     operative, MedDRA 29.0-anchored map (CLEAN_PT2CAT), which drops ambiguous and over-broad terms.
ERROR_TAXONOMY = {
    "RouteError": [
        "Wrong route of drug administration", "Accidental intraarterial injection",
        "Inadvertent injection", "Intra-arterial injection", "Accidental exposure to product",
        "Wrong technique in product usage process", "Incorrect route of product administration",
    ],
    "LASA": [
        "Product name confusion", "Wrong drug administered", "Product confusion",
        "Medication error", "Drug substitution error", "Wrong product administered",
    ],
    "DoseError": [
        "Accidental overdose", "Incorrect dose administered", "Overdose", "Underdose",
        "Drug dose omission", "Wrong drug dosage form administered", "Product dose omission issue",
        "Prescribed overdose",
    ],
    "TimingOther": [
        "Product administration error", "Maladministration", "Drug administered at inappropriate site",
        "Product preparation error", "Intercepted medication error", "Wrong patient",
        "Wrong technique in device usage process",
    ],
}

# (B) Broad extraction superset (used by 02a). Deliberately over-inclusive; 02b re-filters and
#     re-classifies. All matching is uppercase.
BROAD_ERROR_PTS = set(x.upper() for x in [
    # -- everything in (A) --
    "Wrong route of drug administration","Accidental intraarterial injection","Inadvertent injection",
    "Intra-arterial injection","Accidental exposure to product","Wrong technique in product usage process",
    "Incorrect route of product administration","Product name confusion","Wrong drug administered",
    "Product confusion","Medication error","Drug substitution error","Wrong product administered",
    "Accidental overdose","Incorrect dose administered","Overdose","Underdose","Drug dose omission",
    "Wrong drug dosage form administered","Product dose omission issue","Prescribed overdose",
    "Product administration error","Maladministration","Drug administered at inappropriate site",
    "Product preparation error","Intercepted medication error","Wrong patient",
    "Wrong technique in device usage process",
    # -- additional common MedDRA medication-error PTs --
    "Wrong rate of drug administration","Incorrect drug administration rate","Drug administration error",
    "Accidental underdose","Prescribed underdose","Wrong strength","Wrong dose",
    "Product label confusion","Product packaging confusion","Product name issue",
    "Circumstance or information capable of leading to medication error","Wrong technique in drug usage process",
    "Extravasation","Drug titration error","Wrong drug","Contraindicated product administered",
    "Contraindicated drug administered","Product administered to patient of inappropriate age",
    "Drug administered to patient of inappropriate age","Incorrect product formulation administered",
    "Poor quality product administered","Product prescribing error","Drug prescribing error",
    "Product dispensing error","Drug dispensing error","Product substitution issue",
    "Incorrect route of drug administration","Wrong technique in product usage process",
    "Product use issue","Documented hypersensitivity to administered product","Omission of dose",
    "Expired product administered","Product administered at inappropriate site",
    "Incorrect dose administered by product","Wrong drug administered by device",
    "Vaccine administered at inappropriate site","Incorrect drug administration duration",
])

# Extraction-stage PT -> category lookup. Written to the parts files as a diagnostic column only;
# 02b ignores its values and reclassifies from the PT itself via CLEAN_PT2CAT.
_PROV = {}
for _cat, _pts in ERROR_TAXONOMY.items():
    for _p in _pts:
        _PROV[_p.upper()] = _cat

def prov_cat(pt_upper):
    return _PROV.get(pt_upper, "Unclassified")

# (C) Diagnostic regex for 'looks like an error but is not in the superset' PTs, dumped per quarter
#     for the MedDRA reconciliation reported in Supplementary Table S5.
CANDIDATE_ERROR_RE = re.compile(
    r"(?:ERROR|OVERDOSE|UNDERDOSE|MALADMINISTR|WRONG|INCORRECT|INADVERTENT|ACCIDENTAL|CONFUSION|"
    r"SUBSTITUTION|OMISSION|EXTRAVASAT|ADMINISTRATION|PREPARATION|DISPENS|PRESCRIB|INTERCEPTED|"
    r"CONTRAINDICAT|EXPIRED PRODUCT|MEDICATION)"
)

def all_error_pts():
    return sorted(BROAD_ERROR_PTS)
