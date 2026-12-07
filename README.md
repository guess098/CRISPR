# 🧬 CRISPR Sequence Analyzer & Mutation Tracker

A lightweight bioinformatics web application for scanning CRISPR gRNA target sites (**SpCas9** and **Cas12a**), calculating GC content and predicted cleavage efficiency, detecting mutations (substitutions, insertions, and deletions), and translating conserved DNA regions into protein sequences.

## 🚀 Live Demo
👉 **[View Live App on GitHub Pages](https://YOUR_USERNAME.github.io/YOUR_REPO_NAME/)**  
*(Replace the link above with your actual GitHub Pages URL once deployed.)*

---

## ✨ Features

* **CRISPR PAM & Target Scanner:**
  * Supports **SpCas9 (`NGG`)** and **Cas12a (`TTTN`)** PAM rules.
  * Automatically extracts 20-nt spacers, calculates **GC%**, and computes a heuristic **Efficiency Score (0–100)**.
* **Multi-Strand Mutation Tracker:**
  * Compare one or more target/mutant sequences against a reference sequence.
  * Identifies exact **Substitutions**, **Insertions**, and **Deletions** with base-pair indices.
  * Calculates overall **Sequence Similarity (%)** and visualizes results in an interactive bar chart.
* **Conserved Region & Protein Translation:**
  * Extracts matching conserved DNA segments and translates them into amino acid sequences using the standard genetic code.
* **Persistent Comparison History:**
  * Saves past alignment runs locally (via browser `localStorage` in the HTML version or `SQLite` in the Streamlit version) for quick review.

---

## 🛠️ Tech Stack

* **Web Version (`index.html`):** HTML5, CSS3 (Frosted-Glass Clinical Theme), Vanilla JavaScript, Chart.js
* **Python Version (`crispr_app.py`):** Python, Streamlit, Pandas, Altair, SQLite

---

## 📦 Getting Started

### Option 1: Static Web App (GitHub Pages)
No installation required!
1. Clone or download this repository.
2. Open `index.html` directly in any modern web browser.
3. To host it online, push `index.html` to GitHub and enable **Settings → Pages → Deploy from branch (`main`)**.

### Option 2: Run the Streamlit App Locally
If you prefer running the Python version (`crispr_app.py`):

1. **Clone the repository:**
   ```bash
   git clone https://github.com/YOUR_USERNAME/YOUR_REPO_NAME.git
   cd YOUR_REPO_NAME
   ```

2. **Install dependencies:**
   ```bash
   pip install streamlit pandas altair
   ```

3. **Run the application:**
   ```bash
   streamlit run crispr_app.py
   ```

---

## 📂 Project Structure

```text
├── index.html          # Standalone web app for GitHub Pages
├── crispr_app.py       # Original Python/Streamlit application
└── README.md           # Project documentation
```

---

## 🧪 Example Usage

1. Select a CRISPR variant (**SpCas9** or **Cas12a**) from the sidebar.
2. Enter a **Reference Name** (e.g., `GeneX`) and paste your raw reference DNA sequence.
3. Set the number of target strands to compare and paste your mutant/target sequences.
4. Click **Run Sequence Alignment & Save** to view PAM sites, mutations, translated proteins, and similarity charts.

---

## 📄 License

This project is open-source and available under the [MIT License](LICENSE).
