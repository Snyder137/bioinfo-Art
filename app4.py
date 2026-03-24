import streamlit as st
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
import io

# Page Configuration
st.set_page_config(page_title="Bioinfo Pro Tool", page_icon="🧬", layout="wide")

st.title("🧬 Bioinfo Hub: Fetch, Analyze & Translate")
st.markdown("Download sequences from NCBI, analyze base composition, and translate to protein.")

# --- SIDEBAR: Settings ---
st.sidebar.header("NCBI Settings")
user_email = st.sidebar.text_input("Email (Required by NCBI):", value="your_email@example.com")
db_type = st.sidebar.selectbox("NCBI Database:", ["nucleotide", "protein"])
Entrez.email = user_email

# Initialize session state to remember the downloaded data
if 'record' not in st.session_state:
    st.session_state['record'] = None

# --- SECTION 1: NCBI Fetcher ---
st.header("1. NCBI Sequence Downloader")
accession_id = st.text_input("Enter Accession ID:", placeholder="e.g., NM_000564.6")

if st.button("Fetch Data", type="primary"):
    if accession_id:
        try:
            with st.spinner("Fetching data from NCBI... Please wait."):
                # Fetch as GenBank to get full details
                handle = Entrez.efetch(db=db_type, id=accession_id, rettype="gb", retmode="text")
                record = SeqIO.read(handle, "genbank")
                st.session_state['record'] = record
                st.success(f"✅ Successfully loaded: {record.description}")
        except Exception as e:
            st.error(f"Error fetching data: {e}")
    else:
        st.warning("Please enter an Accession ID first.")

# --- SECTION 2: Analytics & Export ---
if st.session_state['record']:
    record = st.session_state['record']
    raw_seq = str(record.seq).upper()
    seq_length = len(raw_seq)
    
    st.divider()
    st.header("2. Sequence Analysis & Export")
    
    # Split into 2 columns: Left for sequence/export, Right for stats
    col1, col2 = st.columns([2, 1])
    
    with col1:
        st.subheader("Sequence Preview")
        # Show only first 2000 characters to prevent browser crash
        preview_seq = raw_seq[:2000] + "\n... [Sequence truncated for preview] ..." if seq_length > 2000 else raw_seq
        st.text_area("Raw Sequence:", value=preview_seq, height=200)
        
        # Export Buttons
        st.write("**Export Options:**")
        btn_col1, btn_col2 = st.columns(2)
        
        fasta_io = io.StringIO()
        SeqIO.write(record, fasta_io, "fasta")
        btn_col1.download_button("📥 Download FASTA", fasta_io.getvalue(), f"{accession_id}.fasta", use_container_width=True)
        
        gb_io = io.StringIO()
        SeqIO.write(record, gb_io, "genbank")
        btn_col2.download_button("📥 Download GenBank (.gb)", gb_io.getvalue(), f"{accession_id}.gb", use_container_width=True)

    with col2:
        st.subheader("Statistics")
        st.metric("Total Length", f"{seq_length:,} {'bp' if db_type == 'nucleotide' else 'aa'}")
        
        # Calculate GC Content and Base Counts (Only for DNA/RNA)
        if db_type == "nucleotide" and seq_length > 0:
            g_count = raw_seq.count('G')
            c_count = raw_seq.count('C')
            gc_content = ((g_count + c_count) / seq_length) * 100
            
            st.metric("GC Content (%)", f"{gc_content:.2f} %")
            
            st.write("**Base Composition:**")
            st.write(f"🧬 **A (Adenine):** {raw_seq.count('A'):,}")
            st.write(f"🧬 **T (Thymine):** {raw_seq.count('T'):,}")
            st.write(f"🧬 **G (Guanine):** {g_count:,}")
            st.write(f"🧬 **C (Cytosine):** {c_count:,}")

# --- SECTION 3: Central Dogma Translator ---
    st.divider()
    st.header("3. Central Dogma Translator (Smart CDS)")
    
    if db_type == "nucleotide":
        if st.button("Translate to mRNA & Protein"):
            with st.spinner("Finding Gene and Translating..."):
                record = st.session_state['record']
                
                # Search for CDS (Coding Sequence) from GenBank data
                cds_feature = None
                for feature in record.features:
                    if feature.type == "CDS":
                        cds_feature = feature
                        break # Select the first gene found
                
                if cds_feature:
                    # Biopython extracts Exons and translates them automatically
                    coding_dna = cds_feature.extract(record.seq)
                    protein_seq = cds_feature.translate(record.seq)
                    
                    st.success(f"💡 Found Coding Sequence (CDS)! It automatically removed introns.")
                    
                    res_col1, res_col2 = st.columns(2)
                    with res_col1:
                        st.write("**Coding DNA (Exons only):**")
                        # Show only first 2000 characters to prevent lag
                        dna_preview = str(coding_dna)[:2000] + ("..." if len(coding_dna) > 2000 else "")
                        st.code(dna_preview)
                        st.info(f"**Coding DNA Length:** {len(coding_dna):,} bp")
                        
                    with res_col2:
                        st.write("**Protein (Translation):**")
                        protein_preview = str(protein_seq)[:2000] + ("..." if len(protein_seq) > 2000 else "")
                        st.code(protein_preview)
                        st.info(f"**Protein Length:** {len(protein_seq):,} aa")
                else:
                    st.warning("⚠️ No CDS (Coding Sequence) found in this record. Translating raw sequence from the start.")
                    # If no CDS is found, translate from the very first base
                    protein_seq = record.seq.translate(to_stop=True)
                    st.write("**Protein:**")
                    st.code(str(protein_seq)[:2000])
    else:
        st.info("Translation feature is disabled because the loaded sequence is already a Protein.")

st.sidebar.divider()
st.sidebar.caption("Powered by Biopython & Streamlit") 
