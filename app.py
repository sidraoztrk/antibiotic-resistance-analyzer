"""Antibiotic Resistance Analyzer - Streamlit web arayüzü."""
import io
from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

from analyzer import analyze, read_fasta

DATABASE = Path(__file__).parent / "data" / "genes.fasta"
COLUMNS = {
    "gene": "Gen",
    "antibiotics": "İlişkili antibiyotikler",
    "contig": "Kontig",
    "start": "Başlangıç",
    "end": "Bitiş",
    "strand": "Zincir",
    "identity": "Benzerlik (%)",
    "coverage": "Kapsama (%)",
}

st.set_page_config(page_title="Antibiotic Resistance Analyzer", page_icon="🧬", layout="wide")
st.title("🧬 Antibiotic Resistance Analyzer")
st.write("*E. coli* genom dizilerinde antibiyotik direnç genlerini tespit eder.")

with st.sidebar:
    st.header("Ayarlar")
    min_identity = st.slider("Minimum benzerlik (%)", 80, 100, 90)
    min_coverage = st.slider("Minimum kapsama (%)", 40, 100, 60)

upload = st.file_uploader("Genom dosyasını yükleyin (FASTA)", type=["fasta", "fa", "fna"])
if upload is None:
    st.info("Analize başlamak için bir FASTA dosyası yükleyin.")
    st.stop()

# Hatalı dosyalarda program çökmek yerine anlaşılır bir mesaj gösterir
try:
    text = upload.getvalue().decode("utf-8-sig").lstrip()
    if not text.startswith(">"):
        raise ValueError("FASTA dosyası '>' ile başlamalıdır.")
    genome = read_fasta(io.StringIO(text))
    genes = read_fasta(DATABASE)
except FileNotFoundError:
    st.error("Gen veritabanı bulunamadı. Önce `python download_genes.py` komutunu çalıştırın.")
    st.stop()
except UnicodeDecodeError:
    st.error("Dosya metin tabanlı bir FASTA dosyası değil.")
    st.stop()
except ValueError as error:
    st.error(f"Geçersiz dosya: {error}")
    st.stop()

with st.spinner("Genom analiz ediliyor..."):
    hits = analyze(genome, genes, min_identity, min_coverage)

col1, col2, col3 = st.columns(3)
col1.metric("Kontig sayısı", len(genome))
col2.metric("Toplam uzunluk (bp)", f"{sum(map(len, genome.values())):,}")
col3.metric("Tespit edilen gen kopyası", len(hits))

if not hits:
    st.warning("Veritabanındaki direnç genlerinden hiçbiri bulunamadı. "
               "Bu sonuç bakterinin duyarlı olduğunu kanıtlamaz.")
    st.stop()

table = pd.DataFrame(hits).rename(columns=COLUMNS)
# Aynı genin birden fazla kopyası numaralandırılır: sul1, sul1 (2), ...
copy = table.groupby("Gen").cumcount() + 1
labels = table["Gen"].where(copy == 1, table["Gen"] + " (" + copy.astype(str) + ")")
st.subheader("Sonuçlar")
st.dataframe(table, hide_index=True)

st.subheader("Benzerlik ve kapsama")
chart_data = table.assign(Gen=labels).melt(id_vars=["Gen", "Kontig", "Başlangıç"],
                        value_vars=["Benzerlik (%)", "Kapsama (%)"],
                        var_name="Ölçüt", value_name="Yüzde")
figure = px.bar(chart_data, x="Gen", y="Yüzde", color="Ölçüt", barmode="group",
                hover_data=["Kontig", "Başlangıç"], range_y=[0, 105])
st.plotly_chart(figure)

st.download_button("Sonuçları indir (CSV)",
                   table.to_csv(index=False).encode("utf-8-sig"),
                   file_name="sonuclar.csv", mime="text/csv")

st.caption("Bu araç eğitim amaçlıdır, klinik tanı için kullanılamaz. "
           "Gen varlığı fenotipik direnci garanti etmez; nokta mutasyonları incelenmez.")
