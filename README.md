# Lipinski's Rule of Five Checker

![Python](https://img.shields.io/badge/Python-3.9%2B-blue)
![Streamlit](https://img.shields.io/badge/Streamlit-1.50-FF4B4B)
![RDKit](https://img.shields.io/badge/Cheminformatics-RDKit-green)
![License](https://img.shields.io/badge/License-MIT-grey)

## 📌 Overview

**Lipinski's Rule of Five Checker** is a specialized cheminformatics tool designed to assess the **drug-likeness** of small molecules. It evaluates whether a chemical compound possesses physicochemical properties consistent with orally active drugs in humans.

The application serves as a rapid filtering tool in early-stage drug discovery, integrating real-time data retrieval from **PubChem** with an interactive molecular editor.

[![Streamlit App](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://lipinski.streamlit.app/)

## 🚀 Key Functionalities

1.  **Dual Input System**
    * **Search:** Query by common chemical name (e.g., *Morphine*, *Aspirin*), IUPAC name or SMILES string.
    * **Draw:** Interactive 2D chemical sketcher (**Ketcher**) for designing novel structures.
2.  **Automated Ro5 Analysis**
    * Instantly calculates Molecular Weight, LogP, Hydrogen Bond Donors, and Acceptors.
    * Flags violations against established pharmaceutical thresholds.
3.  **Data Integration**
    * Retrieves standardized IUPAC names and isomeric SMILES via PubChem PUG REST API.
    * Performs reverse lookups for manually drawn structures.
4.  **Session History**
    * Tracks analyzed compounds within the active session for quick comparison.

## 🔬 Computational Methodology

The application utilizes the **RDKit** library to calculate molecular descriptors. Compliance is evaluated strictly according to **Christopher Lipinski's Rule of Five (1997)**.

A molecule is considered "Drug-Like" if it adheres to the following criteria (or violates no more than one):

| Parameter | Limit | Significance |
| :--- | :--- | :--- |
| **Molecular Weight (MW)** | $\le 500$ Da | Affects permeability and solubility. |
| **LogP (Lipophilicity)** | $\le 5$ | Affects absorption and membrane permeability. |
| **H-Bond Donors** | $\le 5$ | Sum of OH and NH groups. |
| **H-Bond Acceptors** | $\le 10$ | Sum of N and O atoms. |

## 📂 Project Structure

    lipinski-rule-checker/
    ├── app.py              # Main application logic
    ├── style.css           # Custom CSS for UI styling
    ├── requirements.txt    # Python dependencies
    └── README.md           # Documentation

## 🛠️ Installation & Usage

To run this application locally:

1.  **Clone the repository**
    ```bash
    git clone [https://github.com/YOUR_USERNAME/lipinski-rule-checker.git](https://github.com/YOUR_USERNAME/lipinski-rule-checker.git)
    cd lipinski-rule-checker
    ```

2.  **Install dependencies**
    ```bash
    pip install -r requirements.txt
    ```

3.  **Run the application**
    ```bash
    streamlit run app.py
    ```

## 📚 Dependencies

* **Streamlit:** Frontend framework for data apps.
* **RDKit:** Open-source cheminformatics toolkit.
* **Requests:** HTTP library for API communication.
* **Streamlit-Ketcher:** Molecular editor component.

## 📄 License

This project is open-source and available under the MIT License.

---
*Developed as a Bioinformatics Portfolio Project.*
