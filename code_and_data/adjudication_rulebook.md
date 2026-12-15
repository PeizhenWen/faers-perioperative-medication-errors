<!-- Frozen adjudication rulebook, v1.0. Synthesised from three independent blinded drafts
     (anaesthesia, regulatory-pharmacovigilance and adversarial emergency/toxicology lenses)
     BEFORE any case was seen. Handed unchanged to every adjudicator. 16 inter-draft conflicts
     were resolved explicitly during synthesis; see 20_cohort_validation.py. -->

# FROZEN ADJUDICATION RULEBOOK v1.0 — "Was this FAERS report administered in a perioperative / procedural setting?"

Hand this file unchanged to every adjudicator. Do not add, delete, reinterpret or "clinically override" any rule.
Rule IDs are permanent; cite them in every verdict.

---

## 1. SCOPE, VERDICTS, OUTPUT

### 1.1 In scope ("perioperative / procedural")
Administration in the context of: surgery; any anaesthetic (general, regional, neuraxial, local, MAC);
procedural sedation; obstetric anaesthesia/analgesia (labour epidural, caesarean); interventional,
endoscopic, catheter-lab, ECT or imaging procedures; dental and office-based procedures; tracheal
intubation wherever performed; and the immediate pre-/intra-/post-procedural period including PACU and
procedure-related ICU care.

### 1.2 Out of scope
Illicit / non-medical use and community overdose; chronic outpatient pain therapy; self-administration at
home; ward-, clinic- or medical-ICU therapy unconnected to a procedure; pre-hospital/ED resuscitation not
tied to a procedure; occupational, bystander and veterinary exposure; dispensing/product-quality events
with no administration to a patient.

### 1.3 The three verdicts (mutually exclusive, exhaustive)
- **perioperative** — the structured fields contain positive evidence, per an inclusion rule, that the
  administration that generated this report occurred in a setting defined in §1.1.
- **not_perioperative** — the structured fields contain positive evidence, per an exclusion rule, that the
  administration occurred in a setting defined in §1.2, or that no administration to a patient occurred.
- **indeterminate** — the fields are compatible with both and contain no discriminating feature.
  Indeterminate is a substantive measurement result, **not** a skip and **not** a failure. A large
  indeterminate fraction is an expected and publishable outcome.

**Symmetry requirement.** "No exclusion fired" is never evidence for perioperative, and "no inclusion
fired" is never evidence for not_perioperative. Both verdicts require their own positive rule.

### 1.4 Mandatory output per case
1. verdict ∈ {perioperative, not_perioperative, indeterminate}
2. confidence ∈ {high, moderate, low} (§7)
3. every rule ID that fired (e.g. `IN-3, EX-5`)
4. 1–3 **verbatim field values** that drove it (e.g. `drugs[2].route=EPIDURAL`, `indications=[Anaesthesia]`)
5. setting tag (§8) — required for perioperative verdicts only
6. for indeterminate: the **one field** whose population would have decided the case
   (`route_PS`, `indications`, `co_medication`, `dose_form_PS`, `reactions`)

---

## 2. DEFINITIONS USED THROUGHOUT

- **PS entry** = the drug entry in `drugs[]` whose role is PS and whose name is the panel drug. Its own
  `route` and `dose_form` are the *PS route* and *PS dose form*. Never import another entry's route onto it.
- **Field families** (for the two-finding threshold): **(F1)** indications[]; **(F2)** reactions[];
  **(F3)** route/dose_form of any drug entry; **(F4)** co-medication pattern in drugs[];
  **(F5)** demographics/provenance. Two findings from the same family count as ONE.
- **Obligate-procedural molecules (OBL set)**: rocuronium, vecuronium, cisatracurium, atracurium,
  mivacurium, pancuronium, succinylcholine/suxamethonium, sugammadex, remifentanil, etomidate,
  thiopental/thiopentone, protamine sulfate, sevoflurane, desflurane, isoflurane, enflurane, halothane,
  nitrous oxide, xenon. (Neostigmine is **not** in the OBL set — see IN-6/EX-9.)
- **Clinician-only routes (COR set)**: EPIDURAL, PERIDURAL, INTRATHECAL, INTRASPINAL, SUBARACHNOID,
  CAUDAL, PERINEURAL, INFILTRATION, SUBMUCOSAL, INTRA-ARTICULAR/INTRAARTICULAR, INTRAPLEURAL,
  INTRAPERITONEAL, RETROBULBAR, PERIBULBAR, SUBCONJUNCTIVAL, INTRAOCULAR, INTRACAMERAL, INTRACARDIAC,
  INTRACORONARY, INTRA-ARTERIAL, INTRAUTERINE, INTRAVESICAL, INTRAOSSEOUS, INTRATRACHEAL,
  ENDOTRACHEOPULMONARY, DENTAL.
- **Community formulations (COM set)**: TRANSDERMAL / PATCH / TRANSDERMAL SYSTEM; LOZENGE, TROCHE,
  BUCCAL FILM/TABLET, SUBLINGUAL TABLET/SPRAY, NASAL SPRAY, FILM EXTENDED RELEASE; AUTO-INJECTOR, PEN,
  PREFILLED AUTOINJECTOR; ORAL TABLET/CAPSULE/SYRUP/SOLUTION; RECTAL SUPPOSITORY; OPHTHALMIC DROPS;
  TOPICAL CREAM/GEL/JELLY/OINTMENT; metered inhaler for decongestion.
- **Anaesthesia-kit classes (KIT)**: (a) induction/hypnotic — propofol, etomidate, thiopental, ketamine,
  dexmedetomidine; (b) short-acting parenteral opioid — IV fentanyl, remifentanil, sufentanil, alfentanil;
  (c) NMBA; (d) reversal — sugammadex, neostigmine, glycopyrrolate, atropine, edrophonium;
  (e) volatile/N₂O; (f) local anaesthetic by injection; (g) anaesthetic vasopressor — ephedrine,
  phenylephrine (injection); (h) theatre adjuncts — IV ondansetron, IV dexamethasone, single-dose
  cefazolin/cefuroxime, oxytocin/carbetocin, IV tranexamic acid, dantrolene, methylene blue,
  lipid-emulsion rescue.
- **Matching convention**: all string matching is case-insensitive substring matching on lower-cased text;
  accept obvious synonyms and truncations ("INTRAVENOUS (NOT OTHERWISE SPECIFIED)", "IV DRIP",
  "EPIDURAL/CAUDAL", "anesth"/"anaesth"). An exact-string rule silently under-triggers.

---

## 3. STRICT DECISION ORDER (do not reorder)

Work the steps in order and STOP at the first step that returns a verdict.

- **S0 — Read the whole record.** Every element of `indications[]`, every element of `reactions[]`
  (including non-error clinical PTs), the route and dose_form of the PS entry specifically, and all of
  `drugs[]` including role C. A verdict written without all four scans is invalid.
- **S1 — Administration test.** Did any drug reach a patient? If not → **EX-7** or **EX-13**
  (not_perioperative). Otherwise continue.
- **S2 — Tier-1 exclusions.** Test EX-1 … EX-6 in numerical order. Any hit → **not_perioperative**,
  unless the hit is rebutted by the explicit carve-out written inside that rule.
- **S3 — PS-entry formulation gate.** Apply **EX-14**: if the PS route or PS dose form is in the COM set,
  the case is not_perioperative regardless of parenteral routes on concomitants — *except* that if a
  Class-A anchor from IN-1 or IN-2 is also present, the record is contradictory → **ID-7 (indeterminate)**.
- **S4 — Class-A inclusion anchors.** Test IN-1 … IN-11 in numerical order. First hit →
  **perioperative** (with the confidence cap and tag written in that rule).
- **S5 — Tier-2 exclusions.** Test EX-8 … EX-13, EX-15. Any hit → **not_perioperative**.
- **S6 — Two-finding test.** Count Class-B findings (IN-12). **Two or more from DIFFERENT field families**
  → **perioperative** (confidence ≤ moderate). One Class-B finding, or two from the same family, is not enough.
- **S7 — Default.** No verdict yet → run the ID-12 checklist, then **indeterminate**, choosing the most
  specific applicable ID rule.

**Precedence summary:** S2 Tier-1 exclusions > S3 PS formulation gate > S4 Class-A inclusions >
S5 Tier-2 exclusions > S6 Class-B pairs > S7 indeterminate. Class-C items (IN-13) never change a verdict.

---

## 4. INCLUSION RULES (IN-1 … IN-14)

**IN-1 (Class A) — PROCEDURAL INDICATION.** Any element of `indications[]` (on ANY drug, including
concomitants) matching: `anaesth`/`anesth` (general, spinal, epidural, regional, local, caudal, dental,
MAC, induction, maintenance, premedication); `sedation`/`procedural sedation`/`conscious sedation`;
`premedication`; `surger`/`surgical`/`operation`/named operation (arthroplasty, craniotomy, CABG,
tonsillectomy, cataract operation, transplant, biopsy); `procedur`; `caesarean`/`cesarean`;
`labour/labor analgesia`, `labour pain`, `obstetric anaesthesia`, `delivery`; `intubation`/`rapid sequence
induction`; `muscle relaxation`/`neuromuscular block`/`reversal of neuromuscular blockade`;
`endoscop`/`colonoscop`/`bronchoscop`/`gastroscop`; `catheterisation`/`catheterization`/`ablation`;
`cardiopulmonary bypass`; `electroconvulsive`; `heparin reversal`/`anticoagulant reversal` (protamine);
`surgical haemorrhage`/`intraoperative blood loss`/`perioperative bleeding`; `postoperative pain`;
`wound infiltration`; `surgical prophylaxis`. → **perioperative**.

**IN-2 (Class A) — PROCEDURE-SPECIFIC REACTION PT.** Any element of `reactions[]` that cannot be generated
outside a procedural episode: `Malignant hyperthermia`; `Anaesthetic complication` / `Complication of
anaesthesia` (any specifier); `Anaesthesia awareness` / `Awareness during anaesthesia` / `Procedural
awareness` / `Awareness during paralysis`; `Delayed recovery from anaesthesia`; `Emergence delirium`;
`Post-anaesthetic shivering`; `Residual neuromuscular blockade` / `Neuromuscular blockade prolonged` /
`Recurarisation`; `Difficult intubation` / `Failed intubation` / `Endotracheal intubation complication` /
`Cannot intubate cannot oxygenate`; `Total spinal anaesthesia` / `High spinal anaesthesia`; `Post dural
puncture headache`; `Accidental intrathecal administration` / `Accidental epidural administration`;
`Local anaesthetic systemic toxicity`; any PT beginning `Intraoperative…`, `Postoperative…`,
`Post procedural…`, `Perioperative…`, `Procedural…`; `Cardiopulmonary bypass…`; `Tourniquet…`;
`Wrong-site surgery`. → **perioperative**.
*Not covered:* the generic medication-error PTs (`Medication error`, `Wrong drug administered`, `Product
name confusion`, `Accidental overdose`, `Product preparation error`, `Wrong technique in product usage
process`, `Incorrect route of product administration`). These are setting-neutral (see IN-12/§9).

**IN-3 (Class A) — CLINICIAN-ONLY ROUTE.** Any drug entry in `drugs[]` carries a route in the COR set.
→ **perioperative**. Two mandatory checks first:
 (a) **Plausibility.** The route must belong to a drug that can plausibly take it (local anaesthetic,
 opioid, corticosteroid, contrast, clonidine, NMBA, antibiotic for a cavity, TXA in a wrong-route event).
 A COR value attached to an implausible drug (statin, PPI, levothyroxine) is a data-propagation artifact:
 discard it and do not fire IN-3.
 (b) **Pump carve-out.** If EX-5 fires (chronic implanted intrathecal/epidural therapy), IN-3 does not fire.

**IN-4 (Class A) — ANAESTHESIA-KIT ANCHOR.** `drugs[]` contains, in any role, **≥2 agents from DISTINCT KIT
classes (a)–(h)**, at least one of which is the PS panel drug, with parenteral/inhaled or missing routes and
no COM-set dose form on those entries. → **perioperative**.
*Counting:* two drugs from the same class = one class. Fentanyl + midazolam = classes (b)+(a) = fires.
Fentanyl + morphine = one class = does not fire.

**IN-5 (Class A−) — OBLIGATE-PROCEDURAL MOLECULE, PARENTERAL OR INHALED.** The PS panel drug is in the OBL
set AND the PS route is intravenous (any variant), intramuscular, parenteral, inhalational/respiratory, or
missing, AND the PS dose form is an injection/vial/ampoule/prefilled-syringe/powder-for-solution/inhalation
form or missing. → **perioperative**, **confidence capped at moderate**, **flag `OBL-ONLY`** if this is the
only rule that fired. Blocked by: any Tier-1 exclusion; **ID-4** (critical-illness/ICU context); the
substituted-for-a-ward-drug pattern (indications name a clearly non-procedural intended therapy — nausea,
infection, insomnia, hypertension — see EX-15/ID-7).
*Study note:* every `OBL-ONLY` case must be re-scored as indeterminate in the pre-specified sensitivity
analysis; report both.

**IN-6 (Class A) — REVERSAL / RELAXANT PAIRING.** Any NMBA co-reported with sugammadex, neostigmine,
edrophonium or pyridostigmine; **or** injectable neostigmine co-reported with injectable glycopyrrolate or
atropine; **or** any NMBA co-reported with propofol/etomidate/thiopental/ketamine or a volatile.
→ **perioperative**. (This is a named subset of IN-4 kept separate because it is pathognomonic and must
fire even when one member is role C.)

**IN-7 (Class A) — PROCEDURE-EXCLUSIVE LOCAL ANAESTHETIC.** PS drug is ropivacaine, levobupivacaine,
chloroprocaine, articaine, or liposomal bupivacaine (EXPAREL), in an injectable dose form (injection,
solution for injection, injectable suspension, ampoule, vial, cartridge, prefilled syringe), with any route
in COR, INTRAVENOUS, SUBCUTANEOUS or missing. → **perioperative** (unless EX-5).
*Bupivacaine and lidocaine are excluded from IN-7*: bupivacaine outside COR routes is Class B (IN-12);
lidocaine outside COR routes is non-discriminating (ID-6).

**IN-8 (Class A) — WRONG-ROUTE NEURAXIAL DISASTER.** A non-neuraxial panel drug (classically tranexamic
acid; also gentamicin, potassium, vincristine as co-report) recorded with an intrathecal/epidural route,
**or** co-reported PS/SS with bupivacaine/ropivacaine/levobupivacaine together with reaction PTs indicating
drug substitution, wrong route, or accidental neuraxial administration. → **perioperative**.

**IN-9 (Class A) — OBSTETRIC PROCEDURAL ANCHOR.** `indications[]`/`reactions[]` contain caesarean section,
labour/labor analgesia, obstetric anaesthesia, delivery, uterine atony, or postpartum haemorrhage **AND** a
panel drug is present by a neuraxial or parenteral route. → **perioperative**, tag `obstetric`.
Neonatal records (age_unit DY/WK, or `Foetal exposure during pregnancy` / `Maternal exposure during
pregnancy` / neonatal respiratory depression) where the mother received a neuraxial or parenteral panel
drug → perioperative, tag `obstetric`; note the exposed patient is the neonate.
*Co-reported oxytocin/carbetocin/ergometrine WITHOUT any of the above terms is Class B only (IN-12).*

**IN-10 (Class A−, DECLARED BOUNDARY) — EMERGENCY AIRWAY / RSI.** Rapid-sequence induction or emergency
tracheal intubation anywhere (ED, ICU, pre-hospital): an NMBA and/or etomidate/ketamine/propofol with an
explicit airway marker — indication `Endotracheal intubation`/`Tracheal intubation`/`Rapid sequence
induction`, or reaction `Difficult/Failed intubation`, `Cannot intubate cannot oxygenate`, `Awareness during
paralysis`. → **perioperative**, **mandatory tag `emergency_airway`**, confidence ≤ moderate.
*Without an explicit airway marker, critical-illness records go to ID-5, not here.*

**IN-11 (Class A−) — DENTAL / OFFICE / INTERVENTIONAL PROCEDURE.** Route `DENTAL`, or a dental-cartridge
dose form, or an indication naming dental anaesthesia / tooth extraction / root canal / dermatologic or
cosmetic procedure / endoscopy suite / imaging procedure, with lidocaine, articaine, bupivacaine,
epinephrine, midazolam or nitrous oxide. → **perioperative**, **mandatory tag `office_dental`** or
`endoscopy_interventional`. These are procedures under §1.1 and must be neither silently included as
theatre cases nor silently excluded. Without such a term → ID-6/ID-3.

**IN-12 (Class B) — SUPPORTING FINDINGS.** None is sufficient alone; **two from different field families**
(§2) give **perioperative** at confidence ≤ moderate.
 B1 (F4) Anaesthetic vasopressor bundle: injectable ephedrine or phenylephrine co-reported with any of
 propofol, midazolam, IV fentanyl, bupivacaine, ropivacaine, oxytocin, glycopyrrolate, atropine, IV
 ondansetron, a volatile or an NMBA.
 B2 (F4) Obstetric co-medication: oxytocin, carbetocin, ergometrine or methylergometrine with any
 injectable panel drug in a female patient.
 B3 (F1) Surgical-haemostasis context: parenteral tranexamic acid with an indication naming operative or
 post-operative bleeding, arthroplasty, cardiac or spine surgery — or co-reported with
 cefazolin/cefuroxime, heparin, protamine, or a blood-product/cell-saver term.
 B4 (F3) Hospital-exclusive presentation of the PS drug: `INJECTION, EMULSION`; `INHALATION
 VAPOUR/LIQUID/GAS`; concentrated ampoule/vial/prefilled syringe of an anaesthetic agent; dental cartridge;
 local-anaesthetic-with-epinephrine cartridge; liposomal injectable suspension.
 B5 (F3) Bupivacaine (non-liposomal) in an injectable dose form with a non-COR, non-missing parenteral route.
 B6 (F2) A clinician-workflow error PT — `Product preparation error`, `Product dilution error`,
 `Wrong technique in product usage process`, `Product name confusion` between two injectables,
 `Incorrect route of product administration` — **on an injectable PS entry**.
 B7 (F4) Single procedural co-medication: one KIT-class agent besides the PS drug (i.e. IN-4 short by one
 class), or dantrolene, methylene blue, lipid-emulsion rescue, or single-dose surgical antibiotic.
 B8 (F1) Protamine with a heparin co-report and a parenteral route (EX-10 not firing).

**IN-13 (Class C) — WEAK CONTEXT, NEVER COUNTS TOWARD A VERDICT.** reporter_occupation in {MD, PH, RN, OT,
HP}; `weight_kg` recorded; paediatric age with a parenteral panel drug; `drugs[]` length ≥ 4; joint
completeness of the record. Class-C items may only (i) raise confidence from low to moderate on a verdict
already reached, or (ii) be recorded as commentary. They may **never** create a Class-B finding, satisfy the
two-family test, or move a case off indeterminate.

**IN-14 — DRUG-SPECIFIC GATES (binding; override any general reading of the drug name).**
 a. **Fentanyl / sufentanil.** Screen EX-1 and EX-3 FIRST, on every case, and name the PS formulation in
 the audit. Injectable IV/epidural/intrathecal/perineural fentanyl is **never sufficient alone** — it is
 equally the ICU, ED and palliative opioid; it requires IN-1, IN-2, IN-3, IN-4 or IN-6. All
 transdermal/transmucosal/buccal/nasal/lozenge forms → EX-3. Exception: IONSYS iontophoretic system with
 `Postoperative pain` → perioperative, tag `PACU_postop`. DSUVIA sublingual sufentanil (monitored-setting
 product) → treat as injectable, still needs a second anchor.
 b. **Epinephrine.** Perioperative only via IN-1/IN-2/IN-3/IN-4, or a clinician vial/ampoule with
 infiltration/intracameral/perineural/epidural route, or intraoperative anaphylaxis (NMBA/volatile/induction
 agent co-reported). Auto-injector/pen → EX-4. Nebulised for croup, ACLS-only bundle → EX-8/EX-11.
 c. **Tranexamic acid.** Perioperative via IN-8, or parenteral route + B3. Oral tablet with
 menorrhagia / heavy menstrual bleeding / hereditary angioedema / epistaxis → EX-9. Trauma or
 undifferentiated haemorrhage at an unstated location → ID-11.
 d. **Lidocaine.** Perioperative only with a COR route or an explicit procedural term (IN-1/IN-2/IN-11).
 Patch, cream, gel, jelly, viscous oral solution, throat spray, EMLA → EX-9. Otherwise ID-6.
 e. **Propofol / midazolam / ketamine / dexmedetomidine.** Perioperative only via IN-1, IN-2, IN-4 or
 IN-10. Alone, IV, no context → ID-3. Midazolam buccal/nasal/rectal for seizures, subcutaneous in
 palliative care → EX-9. Ketamine/esketamine nasal or oral for depression or chronic pain → EX-8/EX-9;
 ketamine with abuse terms → EX-1.
 f. **Ephedrine / phenylephrine.** Injectable + B1 or IN-1 → perioperative. Oral/nasal decongestant,
 supplement, ophthalmic dilating drops without an ocular-surgery term → EX-9/EX-8. Injectable alone → ID-3.
 g. **Neostigmine.** Injectable + glycopyrrolate/atropine or an NMBA → IN-6. Injectable alone for colonic
 pseudo-obstruction/Ogilvie → EX-8. Oral with myasthenia gravis → EX-9. Injectable alone with no context
 → ID-3.
 h. **Protamine.** Insulin-excipient pattern → EX-10. Otherwise parenteral protamine sulfate = IN-5
 (OBL set) and, with heparin, B8.
 i. **Brand-name overrides on the drug-name string:** EXPAREL = liposomal bupivacaine (IN-7);
 LYSTEDA/CYKLOKAPRON tablets = oral TXA (EX-9); SPRAVATO = intranasal esketamine (EX-8);
 IONSYS = postoperative fentanyl (IN-14a); DURAGESIC/ACTIQ/FENTORA/ABSTRAL/SUBSYS/LAZANDA/MATRIFEN =
 chronic-pain fentanyl (EX-3); EPIPEN/AUVI-Q/JEXT/EMERADE/ANAPEN/SYMJEPI/ADRENACLICK = auto-injector (EX-4);
 SUBLIMAZE/ULTIVA/SUFENTA = injectable theatre opioid.

---

## 5. EXCLUSION RULES (EX-1 … EX-15)

**Tier 1 (tested at S2; override all inclusion rules)**

**EX-1 — ILLICIT / NON-MEDICAL USE, DIVERSION, COMMUNITY OVERDOSE.** `indications[]` or `reactions[]`
contain any of: Drug abuse, Substance abuse, Drug dependence, Opioid/Substance use disorder, Drug abuser,
Intentional product misuse, Drug diversion, Product tampering, Withdrawal syndrome, Toxicity to various
agents or multiple-drug poisoning with illicit co-drugs; **or** `drugs[]` contains heroin, cocaine,
methamphetamine, xylazine, carfentanil, acetylfentanyl, U-47700, a named fentanyl analogue, counterfeit
product, methadone or buprenorphine as OUD therapy, or naloxone as street/EMS rescue.
→ **not_perioperative**, even if an anaesthetic drug is present (staff diversion of propofol/ketamine
falls here). *Community-death signature (all conjuncts required):* death=1, reactions limited to
Overdose / Accidental death / Toxicity to various agents / Respiratory depression, multiple CNS depressants
with unknown routes, no KIT co-drugs, no procedural term. Death by itself contributes nothing (§9).

**EX-2 — INTENTIONAL SELF-HARM, HOMICIDE, MALICIOUS ADMINISTRATION.** Intentional self-injury, Intentional
overdose, Suicide attempt, Completed suicide, Homicide, Deliberate poisoning, or a deliberate wrong-patient
event. → **not_perioperative**, regardless of drug class (this is how succinylcholine, rocuronium and
propofol cases can look theatre-like while being criminal or self-harm events).

**EX-3 — CHRONIC OUTPATIENT OPIOID FORMULATION OR INDICATION.** PS opioid with route TRANSDERMAL, TOPICAL,
CUTANEOUS, BUCCAL, SUBLINGUAL, TRANSMUCOSAL, ORAL or NASAL, or dose form PATCH / TRANSDERMAL SYSTEM /
LOZENGE / TROCHE / FILM / SPRAY, METERED / TABLET, SUBLINGUAL / FILM, EXTENDED RELEASE; **or** indications
containing Chronic pain, Cancer pain, Breakthrough pain, Back pain, Neuropathic pain, Palliative care,
Hospice, Pain management. → **not_perioperative** even when a florid medication-error PT is present
(multiple patches, patch chewed or swallowed, heat exposure, failure to remove the old patch, paediatric
patch ingestion are the archetypal errors of THIS setting) and even when surgical drugs appear as
concomitants. Exception: IONSYS with `Postoperative pain` (IN-14a).

**EX-4 — COMMUNITY EPINEPHRINE AUTO-INJECTOR / SELF-ADMINISTRATION.** Epinephrine with dose form or product
name containing AUTO-INJECTOR / AUTOINJECTOR / PEN / EpiPen / Auvi-Q / Jext / Emerade / Anapen / Symjepi /
Adrenaclick / Twinject; **or** IM/SC route with indications Anaphylactic reaction, Food allergy, Peanut
allergy, Insect sting allergy, Hypersensitivity, Angioedema, Asthma; **or** reactions Injection into
thumb/finger, Digital ischaemia, Device failure to activate, in a household/school context.
Also nebulised racemic epinephrine for croup. → **not_perioperative**.

**EX-5 — CHRONIC IMPLANTED NEURAXIAL PUMP / TUNNELLED CATHETER / HOME INFUSION.** A COR neuraxial route
**but** with co-drugs morphine, hydromorphone, ziconotide, baclofen or clonidine as long-term delivery;
**and/or** indications Chronic pain, Cancer pain, Spasticity, Multiple sclerosis, Failed back surgery
syndrome; **and/or** device reactions Infusion pump issue, Device malfunction, Device occlusion, Product
refill error, Catheter site infection/leakage, Elastomeric pump, Port-a-cath, Home infusion.
→ **not_perioperative**. Carve-out: a report about the **implantation or surgical revision** of the device,
or a refill complication carrying a procedural PT, returns to IN-3.

**EX-6 — OCCUPATIONAL, BYSTANDER, NON-PATIENT OR VETERINARY EXPOSURE.** Reactions include Occupational
exposure to product, Accidental exposure to product (in a non-patient, e.g. a child reaching a patch, a
staff splash), Exposure via skin contact / inhalation / eye contact, Needle stick injury, with no clinical
treatment reaction in the reported patient; **or** the exposed person is theatre/veterinary staff; **or**
`drugs[]` contains veterinary-only agents (xylazine, tiletamine/zolazepam, medetomidine veterinary
formulations, euthanasia solution) or an animal is named. → **not_perioperative** even when the physical
location is an operating theatre: no perioperative administration to the reported patient occurred.

**EX-7 — PRODUCT-QUALITY COMPLAINT, NO ADMINISTRATION.** `reactions[]` consist **only** of product/device
quality PTs — Product quality issue, Product physical issue, Product contamination, Product particulate
matter, Product colour/odour issue, Product label issue, Product packaging issue, Device leakage, Product
availability/supply issue, Product complaint, No adverse event — with **no** clinical reaction PT and
outcomes empty or OT only. → **not_perioperative**.
*Do not sweep in:* `Product name confusion`, `Product label confusion`, `Wrong drug administered`,
`Intercepted medication error`, `Circumstance or information capable of leading to medication error` —
these imply a real clinical workflow (see EX-13 / ID-8).

**Tier 2 (tested at S5)**

**EX-8 — WARD, CLINIC, ED OR MEDICAL-ICU THERAPY WITH AN EXPLICIT NON-PROCEDURAL INDICATION.** The PS drug
has a genuine non-procedural use and `indications[]`/`reactions[]` name that use, with no procedural anchor
anywhere: septic shock, sepsis, cardiogenic shock, ARDS, pneumonia, status epilepticus, epilepsy, agitation,
delirium, terminal/palliative sedation, GI bleeding, hypertension, colonic pseudo-obstruction/Ogilvie,
myasthenia gravis, ventricular arrhythmia, treatment-resistant depression, CRPS, fibromyalgia, chronic
neuropathic-pain infusion, croup, routine diagnostic mydriasis, nasal congestion. → **not_perioperative**.
*Boundary with ID-5:* a **named medical indication** excludes; a bare `Sedation` or `Mechanical
ventilation` with no admission reason does NOT exclude — that is ID-5 (indeterminate).

**EX-9 — AMBULATORY FORMULATION OF A DUAL-USE PANEL DRUG WITH ITS AMBULATORY INDICATION.** Oral tranexamic
acid (menorrhagia, heavy menstrual bleeding, hereditary angioedema, epistaxis, home dental prophylaxis);
oral neostigmine (myasthenia gravis); oral ephedrine/pseudoephedrine (decongestant, weight loss, ma huang);
oral or nasal phenylephrine (cold remedy); ophthalmic phenylephrine/epinephrine drops for non-surgical
dilation or red eye; buccal/nasal/rectal midazolam for seizures (Buccolam, Nayzilam) and subcutaneous
midazolam in hospice; topical lidocaine patch/cream/gel/jelly/spray/EMLA; intranasal esketamine.
→ **not_perioperative**. Exception (check before excluding): intranasal/oral/rectal midazolam, intranasal
fentanyl or oral TXA **with an explicit procedural indication or a co-reported procedural agent** is
procedural premedication → return to IN-1/IN-4.

**EX-10 — PROTAMINE AS AN INSULIN EXCIPIENT.** The "protamine" entry is isophane/NPH insulin or an insulin
mix: dose form injection suspension / pen / cartridge; co-drugs insulins, metformin, GLP-1 agonists;
indications diabetes mellitus or hyperglycaemia; route subcutaneous. → **not_perioperative** (this is not
protamine sulfate therapy).

**EX-11 — OUT-OF-HOSPITAL OR MEDICAL RESUSCITATION.** Epinephrine (or ephedrine/phenylephrine) with
indication Cardiac arrest, Cardio-respiratory arrest or Shock, reported with an ACLS bundle (amiodarone,
vasopressin, norepinephrine, sodium bicarbonate, naloxone) and **no** KIT agent, **no** airway drug and
**no** procedural term. → **not_perioperative**. (Arrest during anaesthesia carries induction/relaxant/
volatile co-drugs and is captured by IN-4.) If the ACLS bundle is absent and nothing else discriminates → ID-3.

**EX-12 — CONSUMER HOME-USE SIGNATURE (all four conjuncts required).** (i) reporter_occupation CN or LW;
(ii) the PS dose form is in the COM set; (iii) no procedural term anywhere in indications[] or reactions[];
(iv) no injectable hospital-only co-drug. → **not_perioperative**. Fewer than four conjuncts → do not fire.
*Never apply to a PS drug with no ambulatory presentation (NMBA, sugammadex, volatile, protamine,
ropivacaine): a consumer may be reporting their own operation.*

**EX-13 — PHARMACY / DISPENSING / PRESCRIBING EVENT WITH NO ADMINISTRATION.** Reactions limited to Product
dispensing error, Product prescribing error, Product label confusion, Product preparation error, reported by
PH, with no clinical reaction PT and no patient outcome, and nothing indicating the product reached a
patient. → **not_perioperative** (the setting is a pharmacy). If any clinical reaction or patient outcome is
present, the event reached the bedside → reassess from S3.

**EX-14 — THE PS ENTRY GOVERNS (anti-contamination rule).** If the PS panel-drug entry itself carries a
route or dose form in the COM set, that governs, even when a concomitant elsewhere in `drugs[]` carries an
INTRAVENOUS, EPIDURAL or inhalational route. → **not_perioperative**. Never transfer a concomitant's route
onto the PS entry, and never let a concomitant's oral route condemn a genuinely injectable PS entry.
*Contradiction carve-out:* if a Class-A anchor from IN-1 or IN-2 is also present, → **ID-7 (indeterminate)**.

**EX-15 — PANEL DRUG IS AN INERT HISTORICAL CONCOMITANT, OR THE INTENDED THERAPY IS CLEARLY NON-PROCEDURAL.**
(a) The panel drug's role is C, the reported error concerns a different, non-panel product administered in an
ambulatory or ward setting, and no route or indication ties the panel drug to a procedure. (b) A look-alike
substitution where `indications[]` records the therapy the patient was actually meant to receive and that
therapy is unambiguously non-procedural (antiemetic on an oncology ward, antibiotic, insulin, ranitidine,
heparin flush on a medical ward) with no procedural PT. → **not_perioperative**. If the intended drug is
known but the location is not inferable → **ID-7**.

---

## 6. INDETERMINATE RULES (ID-1 … ID-12)

**ID-1 — DEFINITION AND DEFAULT.** After S0–S6, no Tier-1 or Tier-2 exclusion fired, no Class-A anchor
fired, and fewer than two Class-B findings from different families exist → **indeterminate**. Operationally:
"I can name the drug and that it was probably injected, and nothing else discriminates."

**ID-2 — THE EMPTY RECORD.** PS route missing or UNKNOWN/OTHER/NOT SPECIFIED **and** PS dose form missing;
`indications[]` empty or only `Product used for unknown indication`; no second informative drug; reactions
only generic error PTs. → **indeterminate**, confidence high (the fields genuinely cannot decide).

**ID-3 — DUAL-USE DRUG, DUAL-USE ROUTE.** Exactly one informative panel drug among fentanyl (injectable),
midazolam, propofol, ketamine, dexmedetomidine, lidocaine, epinephrine (vial), phenylephrine, ephedrine,
tranexamic acid, bupivacaine (non-COR route), with route IV/IM/parenteral/unknown, indication blank or
`Product used for unknown indication`, no procedural PT, no second KIT agent. → **indeterminate**.
Explicitly: *IV + professional reporter + hospitalisation outcome is NOT enough for perioperative.*

**ID-4 — OBLIGATE MOLECULE IN A CRITICAL-ILLNESS CONTEXT (carve-out from IN-5).** An OBL-set drug (typically
cisatracurium, atracurium, rocuronium, vecuronium, or a volatile via ICU vaporiser) where
indications/reactions describe ongoing critical illness or sedation for ventilation (ARDS, respiratory
failure, mechanical ventilation, ICU sedation, prolonged infusion) with **no** airway/procedure/postoperative
marker → **indeterminate**, not perioperative. IN-5 does not fire.

**ID-5 — CRITICAL ILLNESS / ICU WITHOUT A PROCEDURE LINK.** Parenteral panel drug with sedation, mechanical
ventilation, respiratory failure, multi-organ failure, or `Propofol infusion syndrome` / multi-day infusion,
co-drugs norepinephrine/vasopressin/broad-spectrum antibiotics, PTs concerning infusion-rate or pump
programming, **and no named medical admission indication** (which would fire EX-8) **and no procedural or
postoperative term** → **indeterminate**. Post-operative ICU care is in scope, medical ICU care is not, and
these fields do not separate them.

**ID-6 — LOCAL ANAESTHETIC OR LIDOCAINE WITH AN UNSPECIFIED ROUTE.** Bupivacaine, lidocaine (or ketamine,
dexmedetomidine as sole agent) with route missing / OTHER / UNKNOWN / PARENTERAL / TOPICAL, no COR route, no
procedural indication or PT, no second KIT agent → **indeterminate**.

**ID-7 — INTERNAL CONTRADICTION.** A Class-A inclusion anchor and a Tier-1 exclusion (or the EX-14 PS gate)
coexist and cannot be reconciled from the fields — e.g. indications contain both `Anaesthesia` and
`Drug abuse`; PS transdermal fentanyl with rocuronium in `drugs[]`; `Caesarean section` on a male patient;
an NMBA given in error where the intended therapy is a ward medicine. → **indeterminate**; record BOTH
conflicting field values. Do not silently prefer the more congenial field. *Only exception:* if the exclusion
demonstrably governs the erroneous administration itself (the PS entry carries it), exclude per S3.

**ID-8 — NEAR-MISS / INTERCEPTED ERROR WITH NO SETTING CUE.** Reactions = `Intercepted medication error`,
`Circumstance or information capable of leading to medication error`, `Product name confusion` or
`Product label confusion`, injectable form implied, but no indication, no co-medication and no clinical
reaction → **indeterminate**. The workflow is clinical; theatre vs ward vs pharmacy is unrecoverable.

**ID-9 — RECONSTRUCTED RECORD (the only sanctioned use of dates).** If `event_date` is year-only or missing,
or (fda_receipt_date − event_date) > 730 days, **and** the entire inclusion case rests on route or dose_form
(family F3) alone → **indeterminate**. Rationale: in retrospectively assembled reports (literature, legal
intake, periodic backlog) route/dose_form are often copied from the product label. This downgrade never
overturns an IN-1 indication anchor or an IN-2 reaction PT, and it never creates an exclusion.

**ID-10 — PAEDIATRIC / NEONATAL AMBIGUITY.** age < 2 years (or age_unit DY/WK/MON) with IV fentanyl,
midazolam, propofol or a volatile and no procedural anchor → **indeterminate**: NICU/PICU ventilation care,
line insertion, elective intubation and imaging sedation are indistinguishable on these fields. Resolve only
via IN-1/IN-2/IN-3/IN-4/IN-9.

**ID-11 — TRAUMA / UNDIFFERENTIATED HAEMORRHAGE / PRE-HOSPITAL.** Parenteral tranexamic acid (or another
panel drug) with indications Haemorrhage, Trauma, Road traffic accident, Subarachnoid haemorrhage, or
Postpartum haemorrhage at an unstated location, with no surgical co-drug and no procedural PT →
**indeterminate**. Judge the administration that generated the error, not the patient's later trajectory:
pre-hospital and ED administration preceding surgery is not itself perioperative.

**ID-12 — MANDATORY CHECKS BEFORE WRITING INDETERMINATE.** Confirm that you have (a) read EVERY element of
`indications[]`, including those attached to concomitants; (b) read EVERY element of `reactions[]`, including
clinical PTs buried after the error PTs; (c) read the route and dose form of the PS entry specifically;
(d) scanned all of `drugs[]` including role C for KIT agents; (e) confirmed no Tier-1 exclusion and no
Class-A anchor fires. Then **name the one field** that would have decided the case. Indeterminate may not be
used because a record is long, foreign-language-mangled, or has 40 concomitants.

---

## 7. CONFIDENCE (assign exactly one; definitions are binding)

**For perioperative and not_perioperative verdicts:**
- **high** — a Class-A / Tier-1 rule fired on an explicit, unambiguous field value (IN-1, IN-2, IN-3, IN-4,
  IN-6, IN-7, IN-8, IN-9; EX-1, EX-2, EX-3, EX-4, EX-5, EX-6, EX-7, EX-10), **and** no contradicting
  evidence anywhere in the record, **and** no ID-9 downgrade trigger.
- **moderate** — the verdict rests on a capped rule (IN-5 `OBL-ONLY`, IN-10 `emergency_airway`, IN-11
  `office_dental`), **or** on two Class-B findings (S6), **or** on a Tier-2 exclusion (EX-8, EX-9, EX-11,
  EX-12, EX-13, EX-14, EX-15), **or** a Class-A/Tier-1 rule fired but one minor counter-signal exists.
- **low** — the verdict was reached at the minimum threshold **and** an ID-9 credibility trigger applies,
  **or** the deciding field value is ambiguous/free-text-mangled, **or** the rule fired only after applying
  a synonym/plausibility judgement (IN-3a).

**For indeterminate:**
- **high** — the record is genuinely empty or genuinely balanced (ID-2, ID-7); no plausible additional
  reading of the supplied fields would decide it.
- **moderate** — one specific missing field (named per §1.4.6) would have decided it (ID-3, ID-5, ID-6,
  ID-8, ID-10, ID-11).
- **low** — the adjudicator leans one way but cannot reach any rule's threshold. Record the lean in the
  free comment, never in the verdict.

Confidence never changes a verdict, and a verdict is never chosen to justify a confidence level.

---

## 8. SETTING TAGS (required on every perioperative verdict; enable pre-specified sensitivity analyses)

`operating_theatre` · `obstetric` · `endoscopy_interventional` · `office_dental` · `emergency_airway` ·
`PACU_postop` · `unspecified_procedure`

Additional flag: `OBL-ONLY` (IN-5 fired alone). Pre-specified sensitivity analyses: (S-a) reclassify all
`OBL-ONLY` as indeterminate; (S-b) reclassify `emergency_airway` as not_perioperative; (S-c) reclassify
`office_dental` as not_perioperative. Report the primary result and all three.

---

## 9. FORBIDDEN INFERENCES AND PITFALLS (violations invalidate the verdict)

1. **Never** use `outcomes[]`, `death`, `report_type` (EXP/PER/DIR), `occurrence_country`,
   `reporter_country`, `event_date`/`fda_receipt_date`, `age`, `sex` or `weight_kg` **as a reason for a
   verdict**, alone or in combination. Severity, litigation, geography and reporting channel carry no
   setting information. Deaths occur in theatres, on wards and in bedrooms alike; HO means the event caused
   an admission, which if anything suggests a community origin. The **only** sanctioned use of dates is the
   one-directional ID-9 downgrade; the only sanctioned use of country/report_type is none.
2. **Never** exclude on: death or any severity outcome; missing route; missing dose form;
   `Product used for unknown indication`; missing event_date; extreme age; consumer reporter; foreign
   country; small drug count; `Off-label use` / `Product use in unapproved indication` as an isolated PT.
   Each is a documentation property, not a care-setting property.
3. `Product used for unknown indication` is the modal FAERS value and is evidence of **nothing** in either
   direction.
4. **Missingness is scored zero in both directions.** A blank route on a rocuronium report is not evidence
   against a procedure; a blank indication is not evidence of anything. There is no "joint emptiness" rule
   and no "joint completeness" rule — completeness is Class C only (IN-13).
5. `reporter_occupation` is weak and bidirectional. MD/PH/RN/OT/HP means the record was probably copied
   from a chart (credibility), not that the event happened in theatre — professionals report community
   overdoses, clinic anaphylaxis and patch deaths in large numbers. CN/LW never excludes on its own.
6. **Medication-error PTs are setting-agnostic.** `Wrong route of drug administration` fits a chewed patch,
   an auto-injector into a thumb and a syringe swap in theatre equally. They tell you an error occurred, not
   where. They are Class B at most (B6) and never Class A.
7. **The route field is per-drug-entry, not per-report** — and in wrong-route errors the recorded route is
   often the *intended* route, not the route used. Read route together with the error PTs (IN-8), and check
   IN-3(a) plausibility before accepting a neuraxial value.
8. **Intravenous is the weakest possible setting proxy in this dataset.** Wards, EDs, oncology day units,
   dialysis units, infusion clinics and ICUs all give IV drugs.
9. **Do not adjudicate the drug instead of the report.** The panel was chosen *because* it is an anaesthesia
   panel, so the base rate of theatre drugs is high by construction; that is not evidence about any
   individual record. The mirror error is excluding every fentanyl case because fentanyl is "an opioid-crisis
   drug".
10. **The theatre is not automatically in scope**: occupational vapour exposure (EX-6) and product-quality
    complaints about theatre stock (EX-7) involve no administration to the reported patient.
11. **Neuraxial routes are strong but not conclusive** — implanted pumps use exactly these codes (EX-5).
12. **Dual-signature PTs** (`Accidental exposure to product`, `Extravasation`, `Product preparation error`)
    must be resolved with a second field, never alone.
13. **Age/unit traps:** `age_unit` may be DY/WK/MON/DEC — a "9" may be 9 days or 9 decades. A neonatal record
    may be transplacental exposure from maternal anaesthesia (IN-9) or paediatric patch ingestion (EX-3/EX-6).
14. **Multi-suspect and duplicate reports:** adjudicate a report ONCE using the union of its evidence; if a
    record looks like a thinner echo of a fuller one, adjudicate it on its own fields, typically indeterminate.
15. **Never reverse-engineer the algorithm.** Do not reason "this route is probably one the algorithm keeps."
    Route and dose form of the primary suspect are exactly the two fields the algorithm uses; adjudicating on
    them alone guarantees agreement by construction and destroys the validity estimate. Deliberately weight
    `indications[]`, `reactions[]` and the co-medication bundle, which the algorithm does not use.
16. **No target prevalence, no drift.** Do not let the running distribution of your verdicts influence the
    next case; re-apply §3 from scratch every time. After several obvious theatre cases, ambiguous IV cases
    begin to "feel" perioperative — the mandatory naming of driving field values (§1.4.4) is the guard.
17. **Report contradictions; do not resolve them by preference** (ID-7).

---

## 10. CONFLICT RESOLUTION LOG (differences between the three source drafts and the binding resolution)

| # | Conflict | Drafts | Resolution in this rulebook |
|---|---|---|---|
| C1 | Obligate molecule (NMBA/sugammadex/volatile/protamine) alone, parenteral, no other context | D1 P1/P3/P7 = perioperative (Tier A); D3 IN-2 = perioperative; D2 I3 = indeterminate | **IN-5**: perioperative, but confidence capped at *moderate*, flagged `OBL-ONLY`, blocked by ID-4 (ICU context), and mandatorily re-scored as indeterminate in sensitivity analysis S-a. Both readings are reported. |
| C2 | Neuraxial route on ANY drug vs on the PRIMARY SUSPECT only | D1 P4 / D3 IN-3 = any drug; D2 R2 = PS only | **IN-3**: any drug entry counts, but only after the **plausibility check** IN-3(a) (route must belong to a drug that can take it), which removes the route-propagation artifact D2 was guarding against. |
| C3 | PS is a community formulation while a concomitant is IV/neuraxial | D1 E2 / D3 EX-13 = exclude; D2 I7 = indeterminate | **EX-14**: PS entry governs → not_perioperative; **but** if an IN-1 or IN-2 Class-A anchor is also present the record is contradictory → ID-7 indeterminate. |
| C4 | Emergency-department RSI / intubation outside theatre | D1 P17 & D3 IN-12 = perioperative (tagged); D2 R9 = Tier B only | **IN-10**: perioperative (intubation is a procedure per §1.1), **requires an explicit airway marker**, mandatory tag `emergency_airway`, confidence ≤ moderate, sensitivity analysis S-b. Without the airway marker → ID-5. |
| C5 | Medical-ICU sedation | D1 I4 & D3 ID-4 = indeterminate; D2 E9 = not_perioperative | Split by field content: a **named medical admission indication** (septic shock, ARDS, status epilepticus…) → **EX-8** not_perioperative; bare `Sedation`/`Mechanical ventilation` with no admission reason → **ID-5** indeterminate. |
| C6 | Date gap / event-date granularity as evidence | D2 R11 = graded credibility multiplier, may upgrade; D1 I12 & D3 forbid dates entirely | Compromise, one-directional only: **ID-9** — coarse/very old dates can only *downgrade* a verdict resting solely on route/dose_form to indeterminate. Dates may never upgrade, never exclude, and never overturn an indication or reaction anchor. |
| C7 | Country and report_type as provenance evidence | D2 R10(c) allows them; D1 I12 & D3 forbid | **Forbidden** (§9.1). They index reporting systems, not care settings, and using them manufactures agreement with any route-based algorithm. |
| C8 | Record completeness as a "hospital-chart signature" | D2 R10(d) = weak positive evidence, may satisfy the second-family test; D1/D3 silent or hostile | Demoted to **Class C (IN-13)**: may raise confidence, may never satisfy a threshold or create a finding. |
| C9 | Two supporting findings — same family or different? | D1 P0 = any two Tier-B; D2 R1 = two from different families; D3 IN-7 = cap on single-proxy | Adopted D2's stricter form: **S6 requires two Class-B findings from DIFFERENT field families**; correlated pairs (route + dose form, two procedural indications) count as one. |
| C10 | Professional reporter as a Tier-B point | D1 P15 = one Tier-B point; D2/D3 = provenance only | Demoted to **Class C (IN-13)** — cannot contribute to the two-family test. |
| C11 | Injectable local anaesthetics as a single Tier-A anchor | D1 P5 = all injectable LAs Tier A; D2/D3 = route-dependent | Split by molecule: **IN-7** Class A for procedure-exclusive agents (ropivacaine, levobupivacaine, chloroprocaine, articaine, liposomal bupivacaine); bupivacaine → Class B (B5); lidocaine → ID-6 unless a COR route or procedural term. |
| C12 | Dental / office-based procedures | D3 EX-10 = perioperative with tag; D1 I11 = indeterminate unless a procedure term | **IN-11**: perioperative *with* an explicit dental/office procedure term, cartridge dose form, or DENTAL route (tag `office_dental`, sensitivity S-c); otherwise ID-6/ID-3. Decision must be explicit, never by default. |
| C13 | Cardiac arrest / vasopressors | D1 E6 = exclude; D2 R9 = post-arrest procedural care in scope; D3 EX-7 = exclude unless anchor | **EX-11**: excluded only when the full ACLS-bundle conjunction holds and no KIT agent or procedural term is present; otherwise ID-3. |
| C14 | Product-quality rule requiring all demographics missing | D1 E13 / D3 EX-6 require age/sex/weight missing; D2 E6 does not | Demographic emptiness **dropped** as a requirement (§9.4 forbids reading missingness). **EX-7** now turns solely on reactions being exclusively quality PTs with no clinical PT and outcomes empty/OT. |
| C15 | Neostigmine's status | D3 places it in the obligate set; D1 requires the antimuscarinic pairing; D2 treats it as dual-use | Neostigmine **removed from the OBL set**; perioperative only via the **IN-6** pairing; oral/myasthenia → EX-9; Ogilvie → EX-8; injectable alone → ID-3. |
| C16 | Whether "no exclusion fired" supports perioperative | D3 R0 forbids it explicitly; D1/D2 implicit | Adopted D3's formulation as a **binding symmetry requirement** (§1.3), applied in both directions. |

---

## 11. VERDICT RECORD TEMPLATE (copy per case)

```
case_id:
verdict:        perioperative | not_perioperative | indeterminate
confidence:     high | moderate | low
rules_fired:    e.g. IN-3, EX-5
driving_fields: 1-3 verbatim values, e.g. drugs[1].route=EPIDURAL; indications=[Cancer pain]
setting_tag:    (perioperative only) operating_theatre | obstetric | endoscopy_interventional |
                office_dental | emergency_airway | PACU_postop | unspecified_procedure   [+ OBL-ONLY]
missing_field:  (indeterminate only) route_PS | dose_form_PS | indications | reactions | co_medication
comment:        <= 1 line; leans, contradictions, synonym judgements
```
