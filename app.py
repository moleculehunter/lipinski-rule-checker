import json
import urllib.parse
from typing import Optional, Dict, Any, Tuple, List

import requests
import streamlit as st
import urllib3
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw, rdMolDescriptors
from streamlit_ketcher import st_ketcher

# Suppress SSL warnings for cleaner logs
urllib3.disable_warnings(urllib3.exceptions.InsecureRequestWarning)

# --- Configuration & Constants ---
PAGE_TITLE = "Lipinski's Rule of Five Checker"
PUBCHEM_BASE_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
USER_AGENT = "Mozilla/5.0 (BioinfoPortfolioProject)"

# UI Icons Configuration - Centralized control
ICONS = {
    "LAB": "🧪",
    "SUCCESS": "✅",
    "WARNING": "⚠️",
    "ERROR": "❌",
    "SEARCH": "🔍",
    "DRAW": "✏️",
    "DNA": "🧬",
    "DOC": "📄",
}

st.set_page_config(
    page_title=PAGE_TITLE,
    layout="wide",
    initial_sidebar_state="collapsed"
)

# --- Helper Functions ---

def load_css(file_path: str) -> None:
    """Loads external CSS file and injects it into the Streamlit app."""
    try:
        with open(file_path, encoding='utf-8') as f:
            st.markdown(f'<style>{f.read()}</style>', unsafe_allow_html=True)
    except FileNotFoundError:
        st.error(f"Error: CSS file '{file_path}' not found.")

def is_lipinski_compliant(mol: Chem.Mol) -> bool:
    """
    Evaluates if a molecule adheres to Lipinski's Rule of Five.
    Returns: True if zero violations, False otherwise.
    """
    if not mol:
        return False
        
    violations = 0
    if Descriptors.MolWt(mol) > 500: violations += 1
    if Descriptors.MolLogP(mol) > 5: violations += 1
    if Descriptors.NumHDonors(mol) > 5: violations += 1
    if Descriptors.NumHAcceptors(mol) > 10: violations += 1
    
    return violations == 0

def update_history(molecule_data: Dict[str, Any]) -> None:
    """Prepends new molecule data to the session history, avoiding duplicates at the top."""
    history = st.session_state.history
    if history and history[0]['smiles'] == molecule_data['smiles']:
        return
    history.insert(0, molecule_data)

# --- API Interaction ---

def fetch_compound_name(smiles: str) -> Tuple[Optional[str], Optional[str]]:
    """Performs a reverse lookup to get common name and IUPAC name from SMILES."""
    try:
        safe_smiles = urllib.parse.quote(smiles)
        url = f"{PUBCHEM_BASE_URL}/smiles/{safe_smiles}/property/Title,IUPACName/JSON"
        headers = {'User-Agent': USER_AGENT}
        
        response = requests.get(url, headers=headers, timeout=5, verify=False)
        if response.status_code == 200:
            properties = response.json()['PropertyTable']['Properties'][0]
            return properties.get('Title'), properties.get('IUPACName')
    except Exception:
        # Silently fail on connection errors, return None
        pass
    return None, None

def get_molecule_data(query: str) -> Tuple[Optional[Dict[str, Any]], Optional[str], Optional[Dict]]:
    """
    Main logic controller: tries to interpret input as SMILES first, then queries API.
    Returns: (Result Dictionary, Error Message, Debug Log)
    """
    # 1. Try Local SMILES Parsing
    mol = Chem.MolFromSmiles(query)
    if mol:
        common_name, iupac_name = fetch_compound_name(query)
        
        if not common_name:
             formula = rdMolDescriptors.CalcMolFormula(mol)
             common_name = f"Struktura (Wzór: {formula})"
        
        is_compliant = is_lipinski_compliant(mol)

        return {
            "mol": mol,
            "smiles": query,
            "name": common_name,
            "iupac": iupac_name if iupac_name else "Brak danych IUPAC",
            "source": "Input Text",
            "status": is_compliant
        }, None, None

    # 2. Query PubChem API by Name
    safe_name = urllib.parse.quote(query)
    url = f"{PUBCHEM_BASE_URL}/name/{safe_name}/property/CanonicalSMILES,IsomericSMILES,SMILES,Title,IUPACName/JSON"
    headers = {'User-Agent': USER_AGENT}
    debug_log = {"url": url}

    try:
        response = requests.get(url, headers=headers, timeout=10, verify=False)
        
        if response.status_code == 404:
            return None, f"Nie znaleziono: {query}", debug_log
            
        try:
            data = response.json()
        except json.JSONDecodeError:
            debug_log["raw_response"] = response.text
            return None, "Błąd parsowania JSON", debug_log

        properties = data.get('PropertyTable', {}).get('Properties', [])
        if not properties:
            return None, "Pusta odpowiedź z API.", debug_log
            
        item = properties[0]
        smiles_found = item.get('IsomericSMILES') or item.get('CanonicalSMILES') or item.get('SMILES')
        
        if smiles_found:
            mol = Chem.MolFromSmiles(smiles_found)
            if mol:
                is_compliant = is_lipinski_compliant(mol)
                return {
                    "mol": mol,
                    "smiles": smiles_found,
                    "name": item.get('Title', query),
                    "iupac": item.get('IUPACName', 'Brak danych'),
                    "source": "PubChem API",
                    "status": is_compliant
                }, None, debug_log
                
    except Exception as e:
        return None, str(e), debug_log
        
    return None, "Nieznany błąd", debug_log

# --- Main Application Execution ---

load_css("style.css")

# Initialize Session State
if 'current_data' not in st.session_state:
    st.session_state.current_data = None
if 'debug_info' not in st.session_state:
    st.session_state.debug_info = None
if 'history' not in st.session_state:
    st.session_state.history = []

# --- UI Layout ---

# Tabs with constants
tab_search, tab_draw = st.tabs([
    f"{ICONS['SEARCH']} Szukaj", 
    f"{ICONS['DRAW']} Rysuj"
])

# Tab 1: Search Logic
with tab_search:
    with st.form(key='search_form', border=False):
        col_input, col_btn = st.columns([5, 1])
        with col_input:
            search_query = st.text_input("Szukaj", placeholder="Wpisz nazwę leku lub SMILES...", label_visibility="collapsed")
        with col_btn:
            search_submitted = st.form_submit_button("Szukaj", type="primary", use_container_width=True)

    if search_submitted and search_query:
        with st.spinner("Przeszukiwanie bazy..."):
            st.session_state.debug_info = None
            result, error_msg, debug_log = get_molecule_data(search_query)
            
            if result:
                st.session_state.current_data = result
                update_history(result)
            else:
                st.session_state.current_data = None
                st.session_state.debug_info = {"msg": error_msg, "log": debug_log}

    if st.session_state.debug_info:
        st.error(f"{ICONS['ERROR']} {st.session_state.debug_info['msg']}")

# Tab 2: Drawing Logic
with tab_draw:
    drawn_smiles = st_ketcher("c1ccccc1", height=400)
    analyze_btn = st.button("Analizuj Rysunek", type="primary", use_container_width=True)

    if analyze_btn and drawn_smiles:
        mol = Chem.MolFromSmiles(drawn_smiles)
        if mol:
            with st.spinner("Identyfikacja struktury..."):
                common_name, iupac = fetch_compound_name(drawn_smiles)
                
                if not common_name:
                    formula = rdMolDescriptors.CalcMolFormula(mol)
                    display_name = f"Rysunek ({formula})"
                    iupac_display = "Brak danych"
                else:
                    display_name = common_name
                    iupac_display = iupac

                is_compliant = is_lipinski_compliant(mol)

                result_data = {
                    "mol": mol,
                    "smiles": drawn_smiles,
                    "name": display_name,
                    "iupac": iupac_display,
                    "source": "Editor",
                    "status": is_compliant
                }
                st.session_state.current_data = result_data
                st.session_state.debug_info = None
                update_history(result_data)

# --- Results Display ---
current_data = st.session_state.current_data

if current_data:
    mol = current_data['mol']
    
    # Calculate descriptors
    mw = Descriptors.MolWt(mol)
    logp = Descriptors.MolLogP(mol)
    h_donors = Descriptors.NumHDonors(mol)
    h_acceptors = Descriptors.NumHAcceptors(mol)

    # Determine failures
    failures = []
    if mw > 500: failures.append(f"Masa {mw:.1f} > 500")
    if logp > 5: failures.append(f"LogP {logp:.2f} > 5")
    if h_donors > 5: failures.append(f"Donory {h_donors} > 5")
    if h_acceptors > 10: failures.append(f"Akceptory {h_acceptors} > 10")

    # Layout: Container for compact view
    with st.container():
        st.markdown("""<div style="margin-top: 5px;"></div>""", unsafe_allow_html=True)
        
        # Use constant for LAB icon
        st.markdown(f"### {ICONS['LAB']} {current_data['name']}")

        if not failures:
            st.success(f"{ICONS['SUCCESS']} **DRUG-LIKE**: Cząsteczka spełnia wszystkie reguły Lipińskiego")
        else:
            st.error(f"{ICONS['WARNING']} **UWAGA**: Naruszono {len(failures)} reguł(y).")

        col_viz, col_metrics = st.columns([1, 2])
        
        with col_viz:
            st.image(Draw.MolToImage(mol, size=(450, 350)), use_container_width=True)
        
        with col_metrics:
            st.subheader("Parametry")
            
            def render_metric(label, value, limit, unit=""):
                delta = limit - value
                st.metric(label, f"{value:.2f}{unit}", f"{delta:.2f}", delta_color="normal")

            m1, m2 = st.columns(2)
            m3, m4 = st.columns(2)
            
            with m1: render_metric("Masa", mw, 500, " Da")
            with m2: render_metric("LogP", logp, 5)
            with m3: render_metric("Donory", h_donors, 5)
            with m4: render_metric("Akceptory", h_acceptors, 10)

            if failures:
                st.write("")
                st.caption("Szczegóły naruszeń:")
                for fail in failures:
                    # Use constant for bullet point
                    st.markdown(f"- {fail}")

    # Footer Info
    st.markdown("""<div style="margin-top: 5px;"></div>""", unsafe_allow_html=True)
    
    if current_data.get('iupac'):
        with st.expander(f"{ICONS['DOC']} Pełna nazwa (IUPAC)"):
            st.info(current_data['iupac'])
    
    with st.expander(f"{ICONS['DNA']} Pokaż kod SMILES"):
        st.code(current_data['smiles'])

elif not st.session_state.debug_info:
    st.info("Rozpocznij, wpisując nazwę leku lub rysując strukturę.")

# --- Sidebar: History ---
with st.sidebar:
    st.header(f"Historia")
    
    if st.session_state.history:
        for i, item in enumerate(st.session_state.history):
            is_ok = item.get('status', False)
            # Use constants for status icons
            icon = ICONS['SUCCESS'] if is_ok else ICONS['WARNING']
            
            display_name = item['name']
            if len(display_name) > 22:
                display_name = display_name[:22] + "..."
            
            label = f"{icon} {display_name}"

            if st.button(label, key=f"hist_btn_{i}", use_container_width=True):
                st.session_state.current_data = item
                st.session_state.debug_info = None
                st.rerun()
    else:
        st.caption("Brak ostatnich wyszukiwań.")