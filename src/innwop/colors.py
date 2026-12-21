"""Colors and display names of every figure (`COLORS`, `LABELS`)."""

from __future__ import annotations


class Palette(dict):
    """A dict of colors whose keys can also be read as attributes. Its order is the category order."""

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError:
            raise AttributeError(f"no color for {name!r}; this palette has {list(self)}") from None


class COLORS:
    """One palette per variable. Keys are the labels as stored in the data."""

    # treatment arm (`treatment_status`)
    arm = Palette({"naive": "#E08214", "INNWOP": "#2E6DB4"})
    # `response_coarse`
    response = Palette({"not treated": "#9AA0A6", "nonMPR": "#D6604D", "MPR": "#15662F"})
    # pathological response categories, worst to best
    response4 = Palette({"NR": "#D6604D", "pPR": "#E8A33D", "MPR": "#15662F", "pCR": "#0A3218"})
    # tumor, adjacent lung, core biopsy
    tissue = Palette({"TU": "#804810", "GG": "#109D7B", "CB": "#7471B3"})
    sex =Palette({"female": "#D46A92", "male": "#1F5A6B"})
    # blood, plasma and stool sampling: baseline, on treatment, before surgery, after surgery, adjuvant
    timepoint =Palette({"T1": "#9AA0A6", "T2": "#7FA6D6", "T3": "#2E6DB4", "T4": "#1B3F73", "T5": "#0F2242"})
    # this study next to the external single-cell cohorts
    cohort = Palette({
        "INN-WOP01": "#4380C6",         # the treated-arm blue, here and in `trials`
        "Liu 2025": "#73519D",
        "Hu 2023": "#B26740",
        "Yan 2025": "#7694AF",
    })
    # this study next to published neoadjuvant trials
    trials = Palette({
        "INN-WOP01": "#2E6DB4",
        "CheckMate 816": "#D6604D",
        "KEYNOTE-671": "#F1A340",
        "AEGEAN": "#998EC3",
    })
    # histology as pale tints, for annotation tracks
    histology =Palette({"LUAD": "#E5E1F0", "LUSC": "#F7E4D2", "ASC": "#DDEAF0", "other": "#EDEEF0"})
    # histology as a data color (points, bars)
    histology_strong = Palette({"LUAD": "#6B4F30", "LUSC": "#B88957"})
    # PD-L1 tumor proportion score
    pdl1_bins = Palette({"<1%": "#C6D0E0", "1-49%": "#7E96BC", ">=50%": "#3C5488"})
    # PD-L1 tumor proportion score, 0 to 100 %
    pdl1_ramp = ["#EEF4FB", "#1F6FB2"]
    # metabolic response on FDG-PET and radiological response (iRECIST)
    metabolic =Palette({"No": "#EDEEF0", "Yes": "#A9D9BE"})
    irecist = Palette({"PR": "#A9D9BE", "SD": "#EDEEF0", "PD": "#F4D5CF"})
    # stage 0 to IV
    uicc_tier = Palette({"0": "#F5F6F7", "I": "#E7ECF0", "II": "#CDD8E0", "III": "#AEBECB", "IV": "#8DA1B3"})
    # stage after treatment against stage before
    stage_change = Palette({"down": "#2A9D8F", "same": "#CBB994", "up": "#E07A5F"})
    stage_nodes = ["#D9E2E4", "#A9C0C4", "#6E8E96", "#436570", "#243C45"]
    ae_grade = Palette({"1-2": "#9CD3BE", "3-4": "#12715A"})
    # adverse events by presumed mechanism and grade
    ae_class = Palette({
        "irAE_low": "#F4C9A8",
        "irAE_high": "#B4530F",
        "TKI_low": "#A9D6C8",
        "TKI_high": "#12715A",
    })
    # phases and events of the swimmer plot
    timeline = Palette({
        "pre": "#E4E4E4",
        "neoadjuvant": "#2A9D8F",
        "adjuvant": "#3C5488",
        "follow_up": "#A6CEE3",
        "progression": "#D6604D",
    })
    # boxes of the patient-flow chart
    flow = Palette({
        "box_fill": "#EEF3F8",
        "box_edge": "#35618B",
        "box_text": "#16324F",
        "side_fill": "#FBFCFD",
        "side_edge": "#C3CDD8",
        "arrow": "#8A97A5",
        "io_fill": "#E7F1EC",
        "io_edge": "#1B7837",
        "chemo_fill": "#EFEAF2",
        "chemo_edge": "#6E3E86",
    })
    table = Palette({"head_fill": "#1F3A5F", "head_text": "#FFFFFF", "band": "#F2F5F9", "rule": "#C9D3DE"})
    # the light-blue study-design drawing of Figure 1A (fills, frames and gray text)
    study_design = Palette({"panel": "#F1F6FC", "band": "#D9E6F5", "frame": "#C2D3E8", "ring": "#BCCDE2",
                            "muted": "#5F7186"})

    # `cell_type` of the atlas and of the Xenium object
    cell_type = Palette({
        "T cells": "#598769",
        "B cells": "#5575C9",
        "Plasma cells": "#77BEDB",
        "NK cells": "#1BA69F",
        "Monocytes/Macrophages": "#D38380",
        "Neutrophils": "#DE8940",
        "Eosinophils": "#D5B946",
        "cDCs": "#9D80DC",
        "pDCs": "#C588C6",
        "Mast cells": "#D37FA4",
        "Endothelial": "#C75E61",
        "Stroma (Fibro/SMC/Pericyte)": "#708090",
        "Epithelial": "#82653F",
    })
    # every fine state as a shade of its lineage color
    fine_state_by_lineage = Palette({
        "CD 4+ T cells n": "#598769",
        "CD8+ T cells Tem": "#4DAD78",
        "NKT cells/TEMRA": "#3C6A43",
        "CD 4+ T cells m": "#499C69",
        "CD 4+ T cells reg": "#6FB69B",
        "CD8+ T cells Tex": "#3E7348",
        "CD8+ T cells Trm": "#4BA570",
        "CD 4+ T fh": "#479561",
        "CD 4+ T th1-like_CXCL13": "#5CB38A",
        "CD 4+ T cells em": "#79B8A2",
        "CD 8+ T prolif": "#438453",
        "CD 4+ T prolif": "#66B493",
        "CD8+ T cells MAIT": "#53B182",
        "CD8+ T cells TISG": "#417B4E",
        "CD 4+ T regs prolif": "#458D5A",
        "B cells": "#5575C9",
        "Naïve B cells": "#5778CC",
        "B cells FCRL4+": "#797ED7",
        "B cells proliferating": "#407BC8",
        "Plasma cells": "#77BEDB",
        "Plasma Proliferating": "#85B5C9",
        "NK cells": "#1BA69F",
        "ILC": "#42A3B6",
        "NK cells prolif": "#3B9D7E",
        "Macrophages alveolar": "#D38380",
        "Macrophages": "#B95152",
        "Monocyte classical": "#8C424D",
        "Macrophages SPP1": "#A4484F",
        "Monocyte non-classical": "#C55E5C",
        "Macrophage alveolar dividing": "#C8ABA4",
        "Macrophages dividing": "#C57B75",
        "Macrophages CXCL9": "#C5958D",
        "NAN Mature": "#DE8940",
        "NAN Classical": "#D4BE7B",
        "NAN Interferon": "#D07837",
        "TAN Angiogenic": "#DE953B",
        "TAN 1": "#B05C30",
        "TAN Interferon": "#8B482E",
        "Neutrophil Progenitors": "#D8AD53",
        "Eosinophils": "#D5B946",
        "cDC2": "#9D80DC",
        "cDC Mature LAMP3": "#AA86CA",
        "cDC1": "#6F6CC5",
        "pDCs": "#C588C6",
        "Mast cells": "#D37FA4",
        "Mast cells APC": "#E984B2",
        "Endothelial cells capillary": "#C75E61",
        "Endothelial cells angiogenic": "#D46A66",
        "Endothelial cells lymphatic": "#C85F5F",
        "Endothelial cells venous": "#A33E5A",
        "Endothelial cells arterial": "#B8505B",
        "Fibroblasts": "#708090",
        "Smooth Muscle cells": "#708090",
        "Pericytes": "#3A4D55",
        "Fibroblasts adventitial": "#B3B6BC",
        "Fibroblasts alveolar": "#546773",
        "Mesothelial cells": "#929AA5",
        "LUAD": "#82653F",
        "Alveolar cell type 2": "#89735D",
        "LUSC": "#624F45",
        "Ciliated": "#7D6755",
        "LUAD MSLN": "#9E8C71",
        "Neuroendocrine": "#967F64",
        "Goblet cells": "#6F5B4D",
        "Alveolar cell type 1": "#C8C2B0",
        "Club cells": "#A49780",
        "Basal cells": "#BBB29A",
        "stressed T cells": "#D9DCDF",
        "Stressed B cells": "#D9DCDF",
        "NAN high MT": "#D9DCDF",
    })
    neutrophil_state = Palette({
        "Neutrophil Progenitors": "#61BAAA",
        "NAN Classical": "#A8C7D9",
        "NAN Mature": "#4D85C2",
        "NAN high MT": "#8A8A8A",
        "NAN Interferon": "#384B80",
        "TAN Interferon": "#DBAC56",
        "TAN 1": "#D06A50",
        "TAN Angiogenic": "#963D4D",
    })
    endothelial_state = Palette({
        "Angiogenic": "#C16080",
        "Capillary": "#937BD7",
        "Arterial": "#A8452F",
        "Venous": "#3B66B4",
        "Lymphatic": "#6EB078",
    })
    macrophage_state = Palette({
        "Classical monocytes": "#BBA134",
        "Non-classical monocytes": "#B96A30",
        "Macrophages": "#E0929D",
        "CXCL9 TAM": "#3B8E77",
        "SPP1 TAM": "#A03B53",
        "Cycling macrophages": "#9E75B8",
        "Alveolar macrophages": "#4067AA",
        "Cycling alveolar macrophages": "#6BADD4",
    })
    epithelial_state = Palette({
        "Malignant": "#956A44",         # brown, as the tumor cells of the tissue fields (`field`)
        "Alveolar type 2": "#629E5A",
        "Alveolar type 1": "#89B667",
        "Club": "#36979B",
        "Goblet": "#62ABDA",
        "Basal": "#59659C",
        "Ciliated": "#906DC6",
    })
    # T cell states: CD4 warm, CD8 blue to teal
    t_state =Palette({
        "CD 4+ T cells n": "#D9B6AE",
        "CD 4+ T cells m": "#B97B62",
        "CD 4+ T cells em": "#D3928D",
        "CD 4+ T fh": "#B25E5E",
        "CD 4+ T th1-like_CXCL13": "#91535E",
        "CD 4+ T cells reg": "#CD8A59",
        "CD 4+ T regs prolif": "#D09C6D",
        "CD 4+ T prolif": "#E5C0BD",
        "CD8+ T cells Tem": "#6892A8",
        "CD8+ T cells Trm": "#7EA3B5",
        "CD8+ T cells Tex": "#52708A",
        "CD8+ T cells TISG": "#87A9A0",
        "CD8+ T cells MAIT": "#5F978D",
        "NKT cells/TEMRA": "#45657B",
        "CD 8+ T prolif": "#91BFCB",
        "stressed T cells": "#B0B0AB",
    })
    # CD8 Tex split by the terminal-exhaustion signature
    tex_state = Palette({"Tex non-terminal": "#467999", "Tex terminal": "#9D4B4A"})
    # regulatory T cells split on CCR8
    treg_state = Palette({"Treg CCR8-": "#467999", "Treg CCR8+": "#B78D4B", "Treg prolif": "#9D4B4A"})
    b_state = Palette({
        "Naïve B cells": "#9CABD4",
        "B cells": "#6A8AE1",
        "Memory B cells": "#385190",
        "B cells FCRL4+": "#7663AC",
        "GC B cells": "#AE76A8",
        "Plasma cells": "#B89952",
        "Plasmablasts": "#8A6040",
    })
    # gene-set and pathway blocks
    pathway_family = Palette({
        "Interferon": "#497DA1",
        "Immune activation": "#B4554B",
        "Antigen presentation": "#3B7B65",
        "Checkpoint and exhaustion": "#8784CB",
        "Regulatory": "#AC5789",
        "Proliferation": "#5AB6E8",
        "Differentiation": "#6E71C8",
        "Hypoxia and angiogenesis": "#A38F40",
        "Metabolism": "#41A6B5",
        "Signaling": "#8D4287",
        "Granules and effector function": "#6E4F37",
        "Other": "#7F8C8D",
    })
    # gene groups of the endothelial gene panel that are not an endothelial state
    endothelial_gene_group = Palette({
        "Lenvatinib targets": "#4A4F57",
        "Basement membrane": "#8C6D1F",
        "Adhesion": "#2A9D8F",
    })
    interferon_type = Palette({"type I": "#6C4AA5", "type II": "#0E8C8C"})
    # gene programs of the malignant-cell volcano
    malignant_program = Palette({
        "Antigen processing / MHC-I": "#0A5C36",
        "MHC-II": "#C2258F",
        "Interferon response": "#E8552F",
        "Immune checkpoint / evasion": "#3D5A98",
        "Hypoxia / glycolysis": "#D99A16",
        "EMT / ECM / invasion": "#6B4423",
        "Proliferation / cell cycle": "#4FA8D8",
    })
    # the three largest scCellFie metabolic systems; the others in `volcano.mid`
    metabolic_system = Palette({
        "AMINO ACIDS METABOLISM": "#B4238F",
        "LIPIDS METABOLISM": "#1D9A80",
        "CARBOHYDRATES METABOLISM": "#8A6A12",
    })

    # CellCharter niches of the Xenium sections
    niche = Palette({
        "Plasma": "#A17FC9",
        "Neutrophil Niche": "#CB7838",
        "Epithelial–Stromal": "#8ABADF",
        "Epithelial–Myeloid": "#4A76A4",
        "Epithelial excluded": "#3A5F8A",
        "Endothelial–Stromal": "#AE485B",
        "TLS / Lymphocyte": "#639675",
        "Adjacent Stromal": "#9AA0A6",
    })
    # drawings of a tissue field (cell outlines)
    field = Palette({
        "tumor": "#8B5A2B",
        "cd8": "#35C9F0",
        "angiogenic_ec": "#F0409A",
        "other_ec": "#143F7A",
        "other": "#3B3F45",
        "background": "#E4E4E4",
        "transcript": "#FFE61A",
    })
    # cell classes around a mature dendritic cell in a tissue field
    dc_triad = Palette({
        "Mature DC": "#D3A434",
        "CXCL13+ CD4 T": "#91535E",
        "CD8 T": "#439B8F",
        "B cell": "#607FD4",
        "Other": "#E6E8EB",
    })
    # the Xenium cell segmentation stain as displayed by the instrument software
    segmentation_stain = Palette({
        "Nuclear": "#4D74DD",
        "Boundary": "#DD39A3",
        "Interior RNA": "#A4A433",
        "Interior protein": "#468825",
    })
    # transcripts drawn on a Xenium field, one color per group of genes, in drawing order
    transcript_group = Palette({"First": "#FFE61A", "Second": "#35C9F0", "Third": "#FF1AE6"})
    # B cells and the two kinds of plasma cells on a Xenium section; the other cells as two light tints
    plasma_field = Palette({
        "B cell": "#607FD4",
        "IgG plasma": "#B0277A",
        "JCHAIN-high plasma": "#D3A434",
        "Tumor epithelium": "#D8C8B0",
        "Other": "#E6E8EB",
    })
    # single transcripts of the dendritic cell and T cell triads, one color per gene
    triad_gene = Palette({
        "LAMP3": "#E0A800",
        "CXCL13": "#8E2C48",
        "CD8A": "#1F9E89",
        "TCF7": "#2563EB",
        "GZMK": "#E7298A",
    })
    # the cell class of the triads that `dc_triad` does not have
    triad_cell = Palette({"TCF7+ CD8 T": "#2563EB"})
    # immunofluorescence display channels
    if_channel = Palette({
        "PD-L1": "#FF1AE6",
        "CD66b": "#1AFF40",
        "CD31": "#FF4FA3",
        "aSMA": "#3DDC6A",
        "DAPI": "#1F47CC",
    })
    # the CD66b immunofluorescence pictures
    if_cd66b = Palette({"DAPI": "#1F47CC", "CD66b": "#EFA700"})
    # overlays of the H&E lymphocyte and TLS renders, as in the pictures
    he_render = Palette({"lymph_in": "#1F5B9B", "lymph_out": "#969696", "tls": "#00115E", "bed": "#141414"})
    # the tumor-bed render of a single section
    he_render_tls_bed = Palette({
        "lymph_in": "#1F5B9B",
        "lymph_out": "#B0B0B0",
        "tls": "#00115E",
        "tls_out": "#969696",
        "gc": "#F2B701",
        "edge": "#1A1D24",
    })
    # nucleus classes of the H&E cell detection (HistoPLUS) as drawn on the renders
    histoplus_class = Palette({
        "Cancer cell": "#A20051",
        "Lymphocytes": "#1F5B9B",
        "Plasmocytes": "#43008C",
        "Neutrophils": "#CB9400",
        "Macrophages": "#D656C3",
        "Fibroblasts": "#3E2412",
        "Minor Stromal Cell": "#8A895D",
        "Endothelial Cell": "#90D4DE",
        "Epithelial": "#7FB57C",
        "Muscle Cell": "#316B6C",
        "Apoptotic Body": "#454647",
        "Red blood cell": "#C7ADAA",
    })

    # protein classes of the plasma volcano
    protein_class = Palette({
        "Soluble PD-1": "#8885C6",
        "IFN-γ axis": "#2C709D",
        "T cell activation": "#9F3D34",
        "Inflammation": "#7A3775",
        "VEGF/VEGFR": "#A38F40",
        "Epithelial": "#907B62",
        "ECM/stroma": "#32AB9C",
    })
    # what a plasma protein module tracks, where that is not an atlas cell type
    protein_module_link = Palette({"Liver": "#8E4585", "No link": "#C4CAD2"})
    # two protein modules that carry a color of their own
    protein_module = Palette({"IL-cytokine": "#3AA0E8", "VEGFR2/shed": "#55351E"})
    # the most abundant genera, in order of abundance
    stool_genus = Palette({
        "Blautia_A": "#1B4F8A",
        "Bacteroides": "#AEC7E8",
        "Prevotella": "#F0692A",
        "Phocaeicola": "#FFBB78",
        "Faecalibacterium": "#2CA02C",
        "Bifidobacterium": "#98DF8A",
        "Agathobacter": "#D62728",
        "Alistipes": "#FF9896",
        "Akkermansia": "#9467BD",
        "Gemmiger": "#C5B0D5",
        "Enterocloster": "#8C564B",
        "Other": "#DDDDDD",
    })
    # the same genera muted, with Prevotella as the one accent
    stool_genus_muted = Palette({
        "Prevotella": "#7D2E8E",
        "Blautia_A": "#A9C4D9",
        "Bacteroides": "#6F97B5",
        "Phocaeicola": "#C7D8A6",
        "Faecalibacterium": "#8FB58C",
        "Bifidobacterium": "#E6CFA1",
        "Agathobacter": "#C9A27A",
        "Alistipes": "#D9B6C2",
        "Akkermansia": "#B58CA6",
        "Gemmiger": "#B9B4D6",
        "Enterocloster": "#8E8AB8",
        "Fusicatenibacter": "#A8D3CF",
        "Anaerobutyricum": "#6FAFA8",
        "Roseburia": "#E2C4B0",
        "Parabacteroides": "#C08F7C",
        "Ruminococcoides": "#D4D09A",
        "Collinsella": "#A6A66E",
        "Mediterraneibacter": "#C9CED6",
        "Streptococcus": "#8D98A8",
        "Escherichia": "#7F7466",
        "Other": "#E6E8EB",
    })
    # Prevotella-dominant stool or not
    prevotella_dominance = Palette({"dominant": "#7D2E8E", "not dominant": "#E1E3E6"})
    stool_phylum = Palette({
        "Bacillota": "#4953AB",
        "Bacillota_I": "#3F90DD",
        "Bacteroidota": "#99335A",
        "Actinomycetota": "#628202",
        "Pseudomonadota": "#CE6489",
        "Other": "#9AA0A6",
    })
    # branches of the taxonomy tree
    stool_order = Palette({
        "Lachnospirales": "#24508C",
        "Oscillospirales": "#3E9C76",
        "Bacteroidales": "#A23B72",
        "Erysipelotrichales": "#B85E22",
        "Coriobacteriales": "#7A8B16",
        "Christensenellales": "#8E6BBF",
        "Peptostreptococcales": "#B5303C",
        "Lactobacillales": "#E58FB0",
        "TANB77": "#6B4E2E",
        "Enterobacterales": "#4B4B9A",
        "Acidaminococcales": "#2FA7BA",
        "Burkholderiales": "#B07AA1",
        "Actinomycetales": "#C9A227",
        "Gastranaerophilales": "#2F4F4F",
        "Veillonellales": "#8DB33A",
        "Other": "#B4B4B4",
    })
    # direction of a within-patient change from baseline; higher is `timepoint["T3"]`
    stool_change = Palette({"down": "#B07A3C", "flat": "#4A4F55"})
    # rings of the taxonomy tree: lower to higher after treatment
    stool_change_ramp = ["#7A4A18", "#C99A62", "#F7F7F7", "#7FA7D9", "#1F4E8C"]
    stool_tree = Palette({"branch": "#8A8A8A", "ring_edge": "#CFCFCF", "leader": "#9A9A9A"})
    # a permutation null and the observed value against it
    stool_null = Palette({"band": "#C9CED6", "median": "#6E7276", "observed": "#1A1A1A"})
    # TOPOSCORE classes (Derosa et al., Cell 2024)
    stool_toposcore = Palette({"SIG1+": "#8E6BBF", "Gray": "#D5D8DC", "SIG2+": "#2FA7BA"})
    # three summaries of the same stool libraries
    stool_summary =Palette({
        "Genera": "#3E9C76",
        "KEGG gene families": "#8E6BBF",
        "MetaCyc pathways": "#C9A227",
    })
    # Human Protein Atlas intestine tiers of the plasma proteins
    stool_tier = Palette({"Gut epithelial": "#A23B72", "Gut non-epithelial": "#2FA7BA", "Other": "#C9CED6"})

    # a change with no group attached
    direction = Palette({"up": "#B2182B", "down": "#2166AC", "ns": "#BCC0C4"})  # ends of ColorBrewer RdBu, red up
    # the grays of every volcano plot
    volcano = Palette({"ns": "#E8E8E8", "mid": "#BCC0C4", "dark": "#6E7276"})
    # a binary split that is not response
    detected = Palette({"yes": "#B32029", "no": "#4D7EA8"})
    neutral_point = "#3B4450"
    fit = "#1A1A1A"
    image_tag = "#000000"

    def __class_getitem__(cls, name):
        return getattr(cls, name)


class SUPPLEMENT_COLORS(COLORS):
    """The palettes of the supplementary figures: the same as `COLORS` except the categorical palettes below,
    which keep their stronger colors there (the main figures use the muted versions of `COLORS`)."""

    cohort = Palette({
        "INN-WOP01": "#2E6DB4",
        "Liu 2025": "#6A3D9A",
        "Hu 2023": "#B15928",
        "Yan 2025": "#4D7EA8",
    })

    cell_type = Palette({
        "T cells": "#2E8B57",
        "B cells": "#4169E1",
        "Plasma cells": "#87CEEB",
        "NK cells": "#20B2AA",
        "Monocytes/Macrophages": "#CD5C5C",
        "Neutrophils": "#FF8C00",
        "Eosinophils": "#FFD700",
        "cDCs": "#9370DB",
        "pDCs": "#DDA0DD",
        "Mast cells": "#FF69B4",
        "Endothelial": "#DC143C",
        "Stroma (Fibro/SMC/Pericyte)": "#708090",
        "Epithelial": "#8B7355",
    })

    fine_state_by_lineage = Palette({
        "CD 4+ T cells n": "#2E8B57",
        "CD8+ T cells Tem": "#3FB87A",
        "NKT cells/TEMRA": "#164F23",
        "CD 4+ T cells m": "#339E61",
        "CD 4+ T cells reg": "#74CAAA",
        "CD8+ T cells Tex": "#1A5D2C",
        "CD8+ T cells Trm": "#39AB6D",
        "CD 4+ T fh": "#2E9255",
        "CD 4+ T th1-like_CXCL13": "#58C393",
        "CD 4+ T cells em": "#82CFB4",
        "CD 8+ T prolif": "#24783F",
        "CD 4+ T prolif": "#66C69F",
        "CD8+ T cells MAIT": "#4ABF87",
        "CD8+ T cells TISG": "#1F6A35",
        "CD 4+ T regs prolif": "#29854A",
        "B cells": "#4169E1",
        "Naïve B cells": "#4068E1",
        "B cells FCRL4+": "#767AE3",
        "B cells proliferating": "#186DD1",
        "Plasma cells": "#87CEEB",
        "Plasma Proliferating": "#87CEEB",
        "NK cells": "#20B2AA",
        "ILC": "#2BABC2",
        "NK cells prolif": "#169F7B",
        "Macrophages alveolar": "#CD5C5C",
        "Macrophages": "#B6343D",
        "Monocyte classical": "#721D2F",
        "Macrophages SPP1": "#942837",
        "Monocyte non-classical": "#C94F4F",
        "Macrophage alveolar dividing": "#E6C4BB",
        "Macrophages dividing": "#D27B74",
        "Macrophages CXCL9": "#DBA198",
        "NAN Mature": "#FF8C00",
        "NAN Classical": "#FBE18F",
        "NAN Interferon": "#E27300",
        "TAN Angiogenic": "#FDA11D",
        "TAN 1": "#AA4800",
        "TAN Interferon": "#722600",
        "Neutrophil Progenitors": "#FBC657",
        "Eosinophils": "#FFD700",
        "cDC2": "#9370DB",
        "cDC Mature LAMP3": "#B68ADC",
        "cDC1": "#6353DB",
        "pDCs": "#DDA0DD",
        "Mast cells": "#FF69B4",
        "Mast cells APC": "#FF69B4",
        "Endothelial cells capillary": "#DC143C",
        "Endothelial cells angiogenic": "#E95B5A",
        "Endothelial cells lymphatic": "#E8233D",
        "Endothelial cells venous": "#930841",
        "Endothelial cells arterial": "#C40F40",
        "Fibroblasts": "#708090",
        "Smooth Muscle cells": "#708090",
        "Pericytes": "#3A4D55",
        "Fibroblasts adventitial": "#B3B6BC",
        "Fibroblasts alveolar": "#546773",
        "Mesothelial cells": "#929AA5",
        "LUAD": "#8B7355",
        "Alveolar cell type 2": "#80664C",
        "LUSC": "#422E23",
        "Ciliated": "#6C533E",
        "LUAD MSLN": "#A38E6E",
        "Neuroendocrine": "#947A5A",
        "Goblet cells": "#574030",
        "Alveolar cell type 1": "#C8C2B0",
        "Club cells": "#AFA084",
        "Basal cells": "#BBB29A",
        "stressed T cells": "#D9DCDF",
        "Stressed B cells": "#D9DCDF",
        "NAN high MT": "#D9DCDF",
    })

    neutrophil_state = Palette({
        "Neutrophil Progenitors": "#41C9B4",
        "NAN Classical": "#A8D8F2",
        "NAN Mature": "#3B7FC6",
        "NAN high MT": "#8A8A8A",
        "NAN Interferon": "#14245F",
        "TAN Interferon": "#FFC65C",
        "TAN 1": "#E8552F",
        "TAN Angiogenic": "#7E1230",
    })

    endothelial_state = Palette({
        "Angiogenic": "#C5537B",
        "Capillary": "#9677E8",
        "Arterial": "#982000",
        "Venous": "#1B4EA8",
        "Lymphatic": "#70C07D",
    })

    macrophage_state = Palette({
        "Classical monocytes": "#CFAF1D",
        "Non-classical monocytes": "#BA5D01",
        "Macrophages": "#E48F9C",
        "CXCL9 TAM": "#14886D",
        "SPP1 TAM": "#951D42",
        "Cycling macrophages": "#9B66BA",
        "Alveolar macrophages": "#23509D",
        "Cycling alveolar macrophages": "#56B6EC",
    })

    epithelial_state = Palette({
        "Malignant": "#8B5A2B",
        "Alveolar type 2": "#1B9001",
        "Alveolar type 1": "#88C15B",
        "Club": "#02979C",
        "Goblet": "#62BBF4",
        "Basal": "#434E8D",
        "Ciliated": "#8E61CF",
    })

    t_state = Palette({
        "CD 4+ T cells n": "#EFC9C1",
        "CD 4+ T cells m": "#C1785A",
        "CD 4+ T cells em": "#E4A49F",
        "CD 4+ T fh": "#AF4C4F",
        "CD 4+ T th1-like_CXCL13": "#7F3947",
        "CD 4+ T cells reg": "#E19155",
        "CD 4+ T regs prolif": "#EBAC73",
        "CD 4+ T prolif": "#EFC2BF",
        "CD8+ T cells Tem": "#6193AD",
        "CD8+ T cells Trm": "#83AFC5",
        "CD8+ T cells Tex": "#3A5E7B",
        "CD8+ T cells TISG": "#87BCAE",
        "CD8+ T cells MAIT": "#54998D",
        "NKT cells/TEMRA": "#334958",
        "CD 8+ T prolif": "#96CBD8",
        "stressed T cells": "#B0B0AB",
    })

    tex_state = Palette({
        "Tex non-terminal": "#2B6A8F",
        "Tex terminal": "#8C2D30",
    })

    treg_state = Palette({
        "Treg CCR8-": "#2B6A8F",
        "Treg CCR8+": "#C4913F",
        "Treg prolif": "#8C2D30",
    })

    b_state = Palette({
        "Naïve B cells": "#AFC0F2",
        "B cells": "#5578DC",
        "Memory B cells": "#17307F",
        "B cells FCRL4+": "#7A5CC2",
        "GC B cells": "#CA75C3",
        "Plasma cells": "#C9A44C",
        "Plasmablasts": "#7A4A22",
    })

    pathway_family = Palette({
        "Interferon": "#12557D",
        "Immune activation": "#A2080C",
        "Antigen presentation": "#188364",
        "Checkpoint and exhaustion": "#7471B3",
        "Regulatory": "#C2258F",
        "Proliferation": "#4FA8D8",
        "Differentiation": "#6A6AD8",
        "Hypoxia and angiogenesis": "#A9912D",
        "Metabolism": "#0EB2C6",
        "Signaling": "#8B0586",
        "Granules and effector function": "#5B3A1E",
        "Other": "#7F8C8D",
    })

    niche = Palette({
        "Plasma": "#8C6BB1",
        "Neutrophil Niche": "#E8873A",
        "Epithelial–Stromal": "#7FB0D6",
        "Epithelial–Myeloid": "#3F73A8",
        "Epithelial excluded": "#24476E",
        "Endothelial–Stromal": "#C2586A",
        "TLS / Lymphocyte": "#4E9B6C",
        "Adjacent Stromal": "#9AA0A6",
    })

    dc_triad = Palette({
        "Mature DC": "#F2B705",
        "CXCL13+ CD4 T": "#7F3947",
        "CD8 T": "#2A9D8F",
        "B cell": "#5578DC",
        "Other": "#E6E8EB",
    })

    protein_class = Palette({
        "Soluble PD-1": "#7471B3",
        "IFN-γ axis": "#12557D",
        "T cell activation": "#A2080C",
        "Inflammation": "#8B0586",
        "VEGF/VEGFR": "#A9912D",
        "Epithelial": "#8B7355",
        "ECM/stroma": "#2A9D8F",
    })


class INK:
    """Grays for text, axes and the parts of a plot that carry no data."""

    text = "#1A1A1A"
    mid = "#555555"       # secondary text
    soft = "#8A8F96"      # tertiary text, reference lines
    axis = "#333333"      # spines and ticks
    hair = "#C4CAD2"      # image frames, dividers
    ns_line = "#B4BAC2"   # bracket of a comparison that is not significant (main figures)
    grid = "#E4E6E8"
    na = "#F7F7F8"        # a missing value
    neutral = "#EDEEF0"   # "no", "stable", "other"
    white = "#FFFFFF"
    black = "#000000"


# continuous maps by role: a Matplotlib name or a list of colors
COLORMAPS = {
    "expression": "viridis",      # a gene or a score on a UMAP or a tissue field
    "dotplot": "Reds",            # mean expression in a dot plot, scaled per gene
    "diverging": "RdBu_r",        # z-scores, log fold changes, enrichment; red is higher
    "sequential": "magma",        # any other continuous quantity
    "density_neutral": "Greys",
}


class LABELS:
    """Display names of stored labels, and the few phrases that several figures share."""

    arm = {"naive": "Treatment-naive", "INNWOP": "Pembro + Lenva"}
    response = {"not treated": "Treatment-naive", "nonMPR": "non-MPR", "MPR": "MPR"}
    response4 = {"pCR": "pCR", "MPR": "MPR", "pPR": "pPR", "NR": "NR"}
    # definition of the four categories by residual viable tumor
    response4_def = {
        "pCR": "no viable tumor",
        "MPR": "≤ 10% viable",
        "pPR": "> 10% to < 50% viable",
        "NR": "≥ 50% viable",
    }
    neutrophil_state = {"TAN 1": "TAN MHC-II"}
    niche = {"Epithelial–Myeloid": "Epithelial–Myeloid"}
    # the three groups of the response figures, in this order
    response3 = {"not treated": "Treatment-naive", "nonMPR": "non-MPR", "MPR": "MPR"}
    timepoint = {
        "T1": "Baseline",
        "T2": "On treatment",
        "T3": "After Pembro + Lenva",
        "T4": "After surgery",
        "T5": "Adjuvant phase",
    }
    rvt = "Residual viable tumor (%)"
    regimen = "pembrolizumab + lenvatinib"

    # names that are only looked up with an explicit kind
    # tick labels where the full word does not fit
    response_tick = {"not treated": "Naive", "nonMPR": "non-MPR", "MPR": "MPR"}
    cell_type_short = {"Monocytes/Macrophages": "Mono / Mac", "Stroma (Fibro/SMC/Pericyte)": "Stroma"}
    t_state = {
        "CD 4+ T cells n": "CD4 naive",
        "CD 4+ T cells m": "CD4 Tm",
        "CD 4+ T cells em": "CD4 Tem",
        "CD 4+ T fh": "CD4 Tfh",
        "CD 4+ T th1-like_CXCL13": "CD4 Th1-like CXCL13$^{+}$",
        "CD 4+ T cells reg": "CD4 Treg",
        "CD 4+ T regs prolif": "CD4 Treg proliferating",
        "CD 4+ T prolif": "CD4 proliferating",
        "CD8+ T cells Tem": "CD8 Tem",
        "CD8+ T cells Trm": "CD8 Trm",
        "CD8+ T cells Tex": "CD8 Tex",
        "CD8+ T cells TISG": "CD8 TISG",
        "CD8+ T cells MAIT": "CD8 MAIT",
        "NKT cells/TEMRA": "CD8 TEMRA / NKT",
        "CD 8+ T prolif": "CD8 proliferating",
        "stressed T cells": "Stressed T cells",
    }
    # the same states written on a UMAP
    t_state_on_map = {
        "CD 4+ T cells n": "CD4 naive",
        "CD 4+ T cells m": "CD4 Tm",
        "CD 4+ T cells em": "CD4 Tem",
        "CD 4+ T fh": "CD4 Tfh",
        "CD 4+ T th1-like_CXCL13": "CD4 Th1-like",
        "CD 4+ T cells reg": "CD4 Treg",
        "CD8+ T cells Tem": "CD8 Tem",
        "CD8+ T cells Trm": "CD8 Trm",
        "CD8+ T cells Tex": "CD8 Tex",
        "CD8+ T cells TISG": "CD8 TISG",
        "CD8+ T cells MAIT": "CD8 MAIT",
        "NKT cells/TEMRA": "TEMRA / NKT",
        "stressed T cells": "Stressed",
        "proliferating": "Proliferating:\nCD8, CD4, Treg",
    }
    tex_state = {"Tex non-terminal": "Non-terminal Tex", "Tex terminal": "Terminal Tex"}
    tex_state_on_map = {"Tex non-terminal": "Non-terminal", "Tex terminal": "Terminal"}
    treg_state = {
        "Treg CCR8-": "CCR8− Treg",
        "Treg CCR8+": "CCR8$^{+}$ Treg",
        "Treg prolif": "Proliferating Treg",
    }
    treg_state_on_map = {"Treg CCR8-": "CCR8−", "Treg CCR8+": "CCR8$^{+}$", "Treg prolif": "Prolif."}
    b_state = {
        "Naïve B cells": "Naive B",
        "B cells": "B cells",
        "Memory B cells": "Memory B",
        "B cells FCRL4+": "FCRL4$^{+}$ B",
        "GC B cells": "GC B",
        "Plasma cells": "Plasma cells",
        "Plasmablasts": "Plasmablasts",
    }
    # state names in the compositional analysis
    composition_state = {
        "Malignant": "Malignant cells",
        "TAN 1": "TAN MHC-II",
        "TAN Angiogenic": "TAN angiogenic",
        "Plasma cells": "Plasma cells",
        "CD 4+ T fh": "CD4 Tfh",
        "CD8+ T cells Tem": "CD8 Tem",
        "CD8+ T cells Tex": "CD8 Tex",
        "Naïve B cells": "Naive B cells",
        "B cells": "B cells",
        "Memory B cells": "Memory B cells",
    }
    genus = {"Blautia_A": "Blautia A"}
    # rows of the T cell gene-set panels: label of the source table to printed label
    gene_set = {
        "Type-I IFN · Aybey": "Type I IFN",
        "Type-II IFN · Aybey": "Type II IFN",
        "IFN-α response (H)": "IFN-α response",
        "JAK-STAT (P)": "JAK-STAT",
        "Response to type-I IFN (GO)": "Type I IFN response",
        "GZMK⁺ cytokine effector": "GZMK$^{+}$ effector",
        "NK-like effector (FGFBP2+)": "NK-like effector",
        "Cytotoxic granule": "Cytotoxic granules",
        "Effector-memory differentiation": "Effector memory",
        "Tissue residency (Trm)": "Tissue residency",
        "Stem-like / Tpex": "Stem-like / Tpex",
        "Naive": "Naive",
        "Inhibitory checkpoints": "Inhibitory checkpoints",
        "Terminal exhaustion": "Terminal exhaustion",
        "Exhausted CD8 (GSE9650)": "Exhausted CD8",
        "Treg program": "Treg program",
        "Treg differentiation (GO)": "Treg differentiation",
        "PI3K-AKT-mTOR (H)": "PI3K-AKT-mTOR",
        "IL-2 / STAT5 (H)": "IL-2/STAT5",
    }
    gene_set_block = {
        "Interferon": "Interferon",
        "Effector function": "Effector",
        "Differentiation": "Differen-\ntiation",
        "Exhaustion & checkpoint": "Exhaustion",
        "Regulatory & suppression": "Regulatory",
        "Signaling": "Signaling",
    }
    # cell states of the Xenium object
    xenium_state = {
        "Epithelial": "Epithelial",
        "AT1_AT2": "AT1/AT2",
        "Epithelial_SPIB": "SPIB$^{+}$ epi.",
        "Neutrophils": "Neutrophils",
        "Macrophages_SPP1": "SPP1$^{+}$ TAM",
        "Macrophages_CXCL9": "CXCL9$^{+}$ TAM",
        "Macrophages_STAB1": "STAB1$^{+}$ mac.",
        "Macrophages_MARCO": "MARCO$^{+}$ mac.",
        "Monocytes_S100A8": "Classical mono.",
        "Mast cells": "Mast cells",
        "DC_cDC1_CLEC9A": "cDC1",
        "cDC2": "cDC2",
        "DC_Mature_LAMP3": "Mature DC",
        "pDCs": "pDC",
        "T_CD4": "CD4 T",
        "T_CD4_CXCL13": "CD4 Tfh",
        "T_reg": "Treg",
        "T_CD_8_Tem": "CD8 Tem",
        "T_CD8_Trm": "CD8 Trm",
        "T_CD_8_Tex": "CD8 Tex",
        "T_prolif": "T prolif.",
        "NK cells": "NK cells",
        "B cell": "B cells",
        "Plasma_Early": "Plasmablasts",
        "Plasma_IGHG": "IgG plasma",
        "Plasma_JCHAIN": "JCHAIN$^{+}$ plasma",
        "EC_angiogenic": "Angiogenic EC",
        "EC_arterial": "Arterial EC",
        "EC_capillary": "Capillary EC",
        "EC_venous": "Venous EC",
        "EC_lymphatic": "Lymphatic EC",
        "Pericytes": "Pericytes",
        "Perivascular Mural Cells": "Smooth muscle",
        "Fibroblast_1": "TCF21$^{+}$ fibro.",
        "Fibroblast_2": "POSTN$^{+}$ fibro.",
        "Fibroblast_3": "COMP$^{+}$ fibro.",
        "Fibroblast_Tcells": "CCL19$^{+}$ fibro.",
        "inflammatory Fibroblast": "PI16$^{+}$ fibro.",
    }
    # names in the key of the plasma cells on a Xenium section
    plasma_field = {
        "B cell": "B cells",
        "IgG plasma": "IgG plasma cells",
        "JCHAIN-high plasma": "$\\mathit{JCHAIN}$-high plasma cells",
        "Tumor epithelium": "Tumor epithelium",
        "Other": "Other cells",
    }
    # nucleus classes of the H&E cell detection
    histoplus_class = {
        "Cancer cell": "Cancer cells",
        "Lymphocytes": "Lymphocytes",
        "Plasmocytes": "Plasma cells",
        "Neutrophils": "Neutrophils",
        "Macrophages": "Macrophages",
        "Fibroblasts": "Fibroblasts",
        "Minor Stromal Cell": "Minor stromal cells",
        "Endothelial Cell": "Endothelial cells",
        "Epithelial": "Epithelial cells",
        "Muscle Cell": "Muscle cells",
        "Apoptotic Body": "Apoptotic bodies",
        "Red blood cell": "Red blood cells",
    }

    # the kinds `display` searches when none is given, in this order
    shared = ("arm", "response", "response4", "response4_def", "neutrophil_state", "niche", "response3", "timepoint")

    @classmethod
    def display(cls, name: str, kind: str | None = None) -> str:
        """Display name of a stored label, e.g. "TAN 1" -> "TAN MHC-II"; the label itself if it has none."""
        for k in [kind] if kind else cls.shared:
            names = getattr(cls, k, None)
            if isinstance(names, dict) and name in names:
                return names[name]
        return name


def palettes() -> dict:
    """Every entry of `COLORS` by name."""
    return {k: v for k, v in vars(COLORS).items() if not k.startswith("_")}


def palette_for(values, name: str) -> Palette:
    """The colors of palette `name` for the labels that occur in `values`, in palette order."""
    full = COLORS[name]
    present = set(values)
    missing = present - set(full)
    if missing:
        raise KeyError(f"palette {name!r} has no color for {sorted(map(str, missing))}")
    return Palette({k: v for k, v in full.items() if k in present})


def set_scale_anndata(adata, column: str, palette: str | dict | None = None) -> None:
    """Store the colors of `adata.obs[column]` for scanpy; `palette` a name in `COLORS` (default: column) or a dict."""
    colors = palette if isinstance(palette, dict) else COLORS[palette or column]
    if adata.obs[column].dtype.name != "category":
        adata.obs[column] = adata.obs[column].astype("category")
    categories = adata.obs[column].cat.categories
    missing = [c for c in categories if c not in colors]
    if missing:
        raise KeyError(f"no color for {missing} of adata.obs[{column!r}]")
    adata.uns[f"{column}_colors"] = [colors[c] for c in categories]


def cmap(name: str):
    """A continuous map through the colors of a ramp in `COLORS`, e.g. `cmap("pdl1_ramp")`."""
    from matplotlib.colors import LinearSegmentedColormap

    return LinearSegmentedColormap.from_list(name, list(COLORS[name]))


def colormap(role: str):
    """The continuous map for a role: "expression", "dotplot", "diverging", "sequential"."""
    import matplotlib as mpl

    value = COLORMAPS[role]
    if isinstance(value, str):
        return mpl.colormaps[value]
    return mpl.colors.LinearSegmentedColormap.from_list(role, list(value))


def contrast(a: str, b: str) -> float:
    """WCAG contrast ratio of two colors."""
    import numpy as np
    from matplotlib.colors import to_rgb

    def luminance(color):
        rgb = np.array(to_rgb(color))
        linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
        return float(linear @ np.array([0.2126, 0.7152, 0.0722]))

    la, lb = luminance(a), luminance(b)
    return (max(la, lb) + 0.05) / (min(la, lb) + 0.05)


def ink_on(fill) -> str:
    """Text color for a filled chip: white or dark, whichever reads better on that fill."""
    from matplotlib.colors import to_hex

    fill = to_hex(fill)
    return INK.white if contrast(fill, INK.white) >= contrast(fill, INK.text) else INK.text


def show_palettes(names=None, *, width: float = 7.0):
    """Draw the palettes as rows of labeled swatches; all of them, or the ones named. Returns the figure."""
    import matplotlib.pyplot as plt

    chosen = {k: COLORS[k] for k in names} if names else palettes()
    rows = []
    for name, value in chosen.items():
        if isinstance(value, dict):
            rows.append((name, list(value.items())))
        else:
            rows.append((name, [("", color) for color in ([value] if isinstance(value, str) else value)]))
    per_line = 4
    n_lines = sum(-(-len(entries) // per_line) for _, entries in rows)
    fig, ax = plt.subplots(figsize=(width, 0.3 * (n_lines + len(rows)) + 0.2))
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.02, top=0.98)
    ax.set_xlim(0, per_line), ax.axis("off")
    y = 0.0
    for name, entries in rows:
        ax.text(0, y, name, fontsize=8, fontweight="bold", va="bottom")
        for i, (label, color) in enumerate(entries):
            col, line = i % per_line, i // per_line
            ax.add_patch(plt.Rectangle((col, y - 1 - line), 0.1, 0.7, color=color, lw=0))
            ax.text(col + 0.13, y - 0.65 - line, label or color, fontsize=6.5, va="center")
        y -= -(-len(entries) // per_line) + 1.0
    ax.set_ylim(y, 1.0)
    return fig
