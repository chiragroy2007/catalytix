# Catalytix: Precision Enzyme Kinetics

![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Python](https://img.shields.io/badge/python-3.8%2B-blue)
![Status](https://img.shields.io/badge/status-stable-green)

**Catalytix** is a robust computational biology tool designed to model and analyze enzyme kinetics data. It leverages non-linear least squares regression to fit experimental data to the **Michaelis–Menten** equation, providing precise estimates for $V_{max}$ and $K_m$.

Whether you are a researcher, student, or bioinformatician, Catalytix offers both a command-line interface for batch processing and a modern web interface for interactive exploration.

---

## 🔬 The Science

This tool is built upon the foundational principles of enzyme kinetics established by **Leonor Michaelis** and **Maud Menten** in their seminal 1913 paper, *"Die Kinetik der Invertinwirkung"*.

The model describes the rate of enzymatic reactions ($v$) as a function of substrate concentration ($[S]$):

$$ v = \frac{V_{max} [S]}{K_m + [S]} $$

Where:
- **$V_{max}$**: The maximum reaction velocity achieved at saturating substrate concentrations.
- **$K_m$** (Michaelis constant): The substrate concentration at which the reaction rate is half of $V_{max}$. This is often used as a measure of the enzyme's affinity for its substrate.

Catalytix automates the determination of these critical parameters, replacing error-prone manual linearization methods (like Lineweaver-Burk plots) with direct non-linear regression.

---

## 📊 Visual Output

Catalytix generates high-quality plots showing the experimental data overlaid with the fitted curve, along with a residual plot to assess the goodness of fit.

![Enzyme Kinetics Fit](assets/kinetics_fit.png)

*Figure 1: Example output showing the Michaelis-Menten curve fit (top) and residuals (bottom).*

---

## 🚀 Features

- **Dual Interface**:
    - **CLI**: Efficient for scripting and pipelines.
    - **Web App**: Interactive Streamlit dashboard for instant visualization.
- **Statistical Rigor**: Calculates standard deviations for parameters and $R^2$ values.
- **Data Agnostic**: Auto-detects numeric columns in your CSV files.
- **Publication Ready**: Exports high-DPI plots suitable for reports and papers.

---

## 🛠️ Installation

### Prerequisites
- Python 3.8 or higher

### Quick Start
Clone the repository and install the dependencies:

```bash
git clone https://github.com/yourusername/catalytix.git
cd catalytix
pip install -r requirements.txt
```

---

## 💻 Usage

### 1. Interactive Web App (Recommended)
Launch the dashboard to upload data and visualize fits instantly:

```bash
streamlit run app.py
```

### 2. Command Line Interface
Run the analysis directly on your data files:

```bash
python enzyme_kinetics_fitter.py --input data.csv --output-plot my_results.png
```

**Arguments:**
- `--input`: Path to your CSV file.
- `--substrate-col`: (Optional) Name of the substrate column.
- `--velocity-col`: (Optional) Name of the velocity column.
- `--output-json`: (Optional) Save parameters to a JSON file.

---

## 📂 Input Data Format
Your CSV file should look like this:

| Substrate_mM | Rate_uM_s |
|--------------|-----------|
| 0.1          | 0.05      |
| 0.2          | 0.09      |
| ...          | ...       |

---

## 🤝 Contributing
Contributions are welcome! Please feel free to submit a Pull Request.

## 📜 License
This project is licensed under the MIT License.
