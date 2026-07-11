import streamlit as st
import pandas as pd
import re
import sqlite3
from difflib import SequenceMatcher
import json
import altair as alt

# --- 1. Bioinformatics Functions ---

def clean_gene_sequence(sequence):
    if not sequence: return ""
    clean_seq = re.sub(r'[^a-zA-Z]', '', sequence).upper()
    return clean_seq
def calculate_gc_content(sequence):
    if not sequence: return 0.0
    gc_count = sequence.upper().count('G') + sequence.upper().count('C')
    return round((gc_count / len(sequence)) * 100, 2)

def predict_efficiency(spacer, variant="SpCas9"):
    score = 50
    spacer = spacer.upper()
    gc = calculate_gc_content(spacer)
    if 40 <= gc <= 60: score += 20
    elif 30 <= gc < 40 or 60 < gc <= 70: score += 5
    else: score -= 20
    if 'TTTT' in spacer: score -= 30
    if variant == "SpCas9":
        if spacer.endswith('G'): score += 15
        elif spacer.endswith('C'): score -= 15
        if 'GGGG' in spacer: score -= 15
    elif variant == "Cas12a":
        if spacer.startswith(('A', 'T')): score += 10
        if 'GCGC' in spacer: score -= 10
    return max(0, min(100, score))
def scan_crispr_targets(sequence, variant="SpCas9"):
    """Scans for targets based on variant PAM rules."""
    sequence = sequence.upper().strip()
    targets = []
    if variant == "SpCas9":
        # SpCas9 PAM: NGG (simplified as any base + GG)
        for i in range(len(sequence) - 2):
            if sequence[i+1:i+3] == 'GG':
                if i >= 20:
                    spacer = sequence[i-20:i]
                    targets.append({'pos': i-19, 'spacer': spacer, 'pam': sequence[i:i+3], 'gc': calculate_gc_content(spacer), 'score': predict_efficiency(spacer, variant)})
    elif variant == "Cas12a":
        # Cas12a PAM: TTTN
        for i in range(len(sequence) - 3):
            if sequence[i:i+3] == 'TTT':
                if i + 24 <= len(sequence):
                    spacer = sequence[i+4:i+25]
                    targets.append({'pos': i+1, 'spacer': spacer, 'pam': sequence[i:i+4], 'gc': calculate_gc_content(spacer), 'score': predict_efficiency(spacer, variant)})
    return sorted(targets, key=lambda x: x['score'], reverse=True)

DNA_CODONS = {
    'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
    'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
    'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
    'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
    'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
    'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
    'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
    'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
    'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
    'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
    'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
    'TAC': 'Y', 'TAT': 'Y', 'TAA': '_', 'TAG': '_',
    'TGC': 'C', 'TGT': 'C', 'TGA': '_', 'TGG': 'W',
}

def translate_to_protein(dna_seq):
    protein_seq = []
    for i in range(0, len(dna_seq) - len(dna_seq) % 3, 3):
        codon = dna_seq[i:i+3]
        if codon in DNA_CODONS:
            protein_seq.append(DNA_CODONS[codon])
        else:
            protein_seq.append('X')
    return ''.join(protein_seq)

def get_matching_sequence(ref_seq, target_seq):
    s = SequenceMatcher(None, ref_seq, target_seq)
    matching_parts = []
    for block in s.get_matching_blocks():
        a, b, size = block
        if size > 0:
            matching_parts.append(ref_seq[a:a+size])
    return ''.join(matching_parts)

def find_mutated_areas(ref_seq, target_seq):
    s = SequenceMatcher(None, ref_seq, target_seq)
    similarity = s.ratio() * 100
    mutations = []

    for opcode, i1, i2, j1, j2 in s.get_opcodes():
        if opcode == 'replace':
            mutations.append({
                'type': 'SUBSTITUTION',
                'ref_start': i1, 'ref_end': i2,
                'target_start': j1, 'target_end': j2,
                'ref_segment': ref_seq[i1:i2],
                'target_segment': target_seq[j1:j2]
            })
        elif opcode == 'delete':
            mutations.append({
                'type': 'DELETION',
                'ref_start': i1, 'ref_end': i2,
                'target_start': j1, 'target_end': j1,
                'ref_segment': ref_seq[i1:i2],
                'target_segment': ''
            })
        elif opcode == 'insert':
            mutations.append({
                'type': 'INSERTION',
                'ref_start': i1, 'ref_end': i1,
                'target_start': j1, 'target_end': j2,
                'ref_segment': '',
                'target_segment': target_seq[j1:j2]
            })
    return similarity, mutations

# --- 2. Database Integration ---

DB_NAME = 'crispr_sequence_data.db'

def init_db():
    conn = sqlite3.connect(DB_NAME)
    c = conn.cursor()
    c.execute('''
        CREATE TABLE IF NOT EXISTS comparisons (
            id INTEGER PRIMARY KEY AUTOINCREMENT,
            ref_name TEXT NOT NULL,
            target_name TEXT NOT NULL,
            similarity REAL NOT NULL,
            mutations TEXT
        )
    ''')
    conn.commit()
    conn.close()

def save_comparison(ref_name, target_name, similarity, mutations):
    conn = sqlite3.connect(DB_NAME)
    c = conn.cursor()
    mutations_json = json.dumps(mutations)
    c.execute(
        "INSERT INTO comparisons (ref_name, target_name, similarity, mutations) VALUES (?, ?, ?, ?)",
        (ref_name, target_name, similarity, mutations_json)
    )
    conn.commit()
    conn.close()

def get_history():
    conn = sqlite3.connect(DB_NAME)
    df = pd.read_sql_query("SELECT * FROM comparisons ORDER BY id DESC", conn)
    conn.close()
    return df

init_db()

# --- 3. Streamlit UI Components ---

def set_page_style():
    st.set_page_config(layout="wide", page_title="CRISPR Sequence Analyzer")
    BACKGROUND_IMAGE_URL = "https://upload.wikimedia.org/wikipedia/commons/e/e0/DNA_replication_fork.png"
    st.markdown(
        f"""
        <style>
        .stApp {{
            background-image: linear-gradient(rgba(0,0,0,0.8), rgba(0,0,0,0.8)), url("{BACKGROUND_IMAGE_URL}");
            background-size: cover;
            background-position: center;
            background-repeat: no-repeat;
            background-attachment: fixed;
            color: white;
        }}
        .stTextInput>label, .stTextArea>label, .stNumberInput>label, .stSelectbox>label, .stCheckbox>label, .stRadio>label, .stButton>button, .stExpander>div>div>div>div, .stExpander {{
            color: white;
        }}
        .streamlit-expanderHeader {{ color: #ADD8E6; }}
        .stMarkdown h1, .stMarkdown h2, .stMarkdown h3, .stMarkdown h4, .stMarkdown h5, .stMarkdown h6 {{
            color: #90EE90;
        }}
        </style>
        """,
        unsafe_allow_html=True
    )
    st.title("🧬 CRISPR Sequence Analyzer & Mutation Tracker")

def render_sidebar_inputs():
    st.sidebar.header("Reference Sequence Input")
    ref_name = st.sidebar.text_input("Reference Name", "GeneX")
    ref_sequence_raw = st.sidebar.text_area("Paste Raw Reference Sequence Here", "ATGC GGC TAA TGC CAT CGA TGA TCG", height=200)
    ref_sequence = clean_gene_sequence(ref_sequence_raw)
    st.sidebar.info(f"Cleaned Reference Length: {len(ref_sequence)}")
    return ref_name, ref_sequence

def render_target_inputs():
    st.header("Target Sequence Comparison")
    num_targets = st.number_input("Number of Target Strands to Compare", min_value=1, value=1, step=1)
    target_inputs = []
    for i in range(num_targets):
        st.subheader(f"Target Strand {i+1}")
        col1, col2 = st.columns(2)
        with col1:
            target_name = st.text_input(f"Target {i+1} Name", f"Mutant{i+1}", key=f"target_name_{i}")
        with col2:
            target_sequence_raw = st.text_area(f"Target {i+1} Sequence", "ATGC GGC TAA NGT CAT CGA TGA TCGA", height=150, key=f"target_seq_{i}")
        cleaned_target_seq = clean_gene_sequence(target_sequence_raw)
        st.info(f"Cleaned Target {i+1} Length: {len(cleaned_target_seq)}")
        target_inputs.append({'name': target_name, 'sequence': cleaned_target_seq})
    return target_inputs

def display_analysis_results(ref_name, ref_sequence, target_inputs, variant): # <--- Added 'variant' here
    st.subheader("Analysis Results")
    st.write(f"### Reference Target Scan ({variant})")
    ref_targets = scan_crispr_targets(ref_sequence, variant)
    st.table(pd.DataFrame(ref_targets))
    
    all_similarity_scores = []
    for i, target_data in enumerate(target_inputs):
        target_name = target_data['name']
        target_sequence = target_data['sequence']
        
        if not target_sequence:
            st.warning(f"Skipping analysis for Target {i+1} ('{target_name}') due to empty sequence.")
            continue

        st.markdown(f"### Results for **{target_name}**")
        similarity, mutations = find_mutated_areas(ref_sequence, target_sequence)
        st.write(f"Similarity with Reference: **{similarity:.2f}%**")
        st.write(f"Target Length: **{len(target_sequence)}** bp")
        
        all_similarity_scores.append({'Target': target_name, 'Similarity': similarity})
        
        # Now 'variant' is available here to be passed to scan_crispr_targets
        with st.expander(f"🎯 Click to View CRISPR Target Sites in {target_name}"):
            targets = scan_crispr_targets(target_sequence, variant)
            st.table(pd.DataFrame(targets))

        matching_dna = get_matching_sequence(ref_sequence, target_sequence)
        st.text_area("🔬 Matching DNA Sequence (Conserved Region)", matching_dna, height=100, key=f"matching_dna_area_{i}")
        translated_protein = translate_to_protein(matching_dna)
        st.info(f"🧬 Translated Protein Sequence of Match: `{translated_protein}`")

        if mutations:
            with st.expander(f"🔍 Click to View Detailed Mutations for {target_name}"):
                for mut in mutations:
                    st.write(f"- **Type**: {mut['type']}")
                    if mut['type'] == 'SUBSTITUTION':
                        st.write(f"  Ref: `{mut['ref_segment']}` at index {mut['ref_start']} -> Target: `{mut['target_segment']}` at index {mut['target_start']}")
                    elif mut['type'] == 'DELETION':
                        st.write(f"  Deletion of `{mut['ref_segment']}` from Reference at index {mut['ref_start']}")
                    elif mut['type'] == 'INSERTION':
                        st.write(f"  Insertion of `{mut['target_segment']}` into Target at index {mut['target_start']}")
        else:
            st.success(f"No significant mutations found between Reference and {target_name}.")

        save_comparison(ref_name, target_name, similarity, mutations)
    st.success("Analysis complete and results saved to history!")

    if all_similarity_scores:
        st.markdown("### Similarity Scores Visualization")
        df_similarity = pd.DataFrame(all_similarity_scores)
        chart = alt.Chart(df_similarity).mark_bar().encode(
            x=alt.X('Target:N', sort=None, title='Target Sequence'),
            y=alt.Y('Similarity:Q', title='Similarity Score (%)', axis=alt.Axis(format='.1f')),
            tooltip=['Target', alt.Tooltip('Similarity', format='.2f')]
        ).properties(title='Similarity Scores of Target Sequences vs. Reference').interactive()
        st.altair_chart(chart, use_container_width=True)
def display_history_table():
    st.markdown("--- ")
    st.header("Comparison History")
    history_df = get_history()
    if not history_df.empty:
        display_df = history_df[['id', 'ref_name', 'target_name', 'similarity']].copy()
        display_df['similarity'] = display_df['similarity'].apply(lambda x: f"{x:.2f}%")
        st.dataframe(display_df, hide_index=True)

        st.subheader("View Detailed Mutations from History")
        selected_id = st.selectbox("Select Comparison ID to view mutations", history_df['id'].tolist())
        if selected_id:
            selected_entry = history_df[history_df['id'] == selected_id].iloc[0]
            st.write(f"**Reference:** {selected_entry['ref_name']} | **Target:** {selected_entry['target_name']} | **Similarity:** {selected_entry['similarity']:.2f}%")
            
            mutations_from_db = json.loads(selected_entry['mutations'])
            if mutations_from_db:
                with st.expander(f"🔍 Click to View Detailed Mutations for ID {selected_id}"):
                    for mut in mutations_from_db:
                        st.write(f"- **Type**: {mut['type']}")
                        if mut['type'] == 'SUBSTITUTION':
                            st.write(f"  Ref: `{mut['ref_segment']}` at index {mut['ref_start']} -> Target: `{mut['target_segment']}` at index {mut['target_start']}")
                        elif mut['type'] == 'DELETION':
                            st.write(f"  Deletion of `{mut['ref_segment']}` from Reference at index {mut['ref_start']}")
                        elif mut['type'] == 'INSERTION':
                            st.write(f"  Insertion of `{mut['target_segment']}` into Target at index {mut['target_start']}")
            else:
                st.info("No mutations recorded for this comparison.")
    else:
        st.info("No comparison history yet.")

def main():
    set_page_style()
    variant = st.sidebar.selectbox("choose CRIAPR Variant" , ["SpCas9","Cas12a"])
    ref_name, ref_sequence = render_sidebar_inputs()
    target_inputs = render_target_inputs()
    if st.button("Run Sequence Alignment & Save"):
        if not ref_sequence:
            st.error("Please provide a valid Reference Sequence.")
        else:
            display_analysis_results (ref_name, ref_sequence, target_inputs, variant)
            
            display_history_table()

if __name__ == "__main__":
    main()
