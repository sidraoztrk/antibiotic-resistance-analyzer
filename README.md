# 🧬 Antibiotic Resistance Analyzer

*E. coli* genom dizilerinde (FASTA) seçilmiş antibiyotik direnç genlerini tespit eden Streamlit tabanlı web aracı.

## Özellikler
- FASTA dosyası yükleme ve dosya doğrulama
- k-mer ile aday bölge araması ve Smith-Waterman yerel hizalaması (Biopython)
- İki zincirde de arama
- Ayarlanabilir benzerlik (varsayılan %90) ve kapsama (varsayılan %60) eşikleri
- Sonuç tablosu, etkileşimli grafik ve CSV indirme

## Aranan genler

| Gen | İlişkili antibiyotikler |
|---|---|
| blaTEM-1 | Penisilinler |
| blaCTX-M-15 | Geniş spektrumlu sefalosporinler |
| blaNDM-1, blaKPC-2 | Karbapenemler ve diğer beta-laktamlar |
| blaOXA-48 | Karbapenemler |
| tet(A), tet(B) | Tetrasiklinler |
| sul1, sul2 | Sülfonamidler |
| dfrA17 | Trimetoprim |
| qnrS1 | Kinolonlar (azalmış duyarlılık) |
| mcr-1.1 | Kolistin |

Referans diziler NCBI AMRFinderPlus veritabanından alınmıştır.

## Kurulum ve çalıştırma

```bash
git clone https://github.com/sidraoztrk/antibiotic-resistance-analyzer.git
cd antibiotic-resistance-analyzer
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Gen veritabanı (`data/genes.fasta`) depoda hazırdır. Yeniden indirmek için: `python download_genes.py`

Komut satırından kullanım: `python analyzer.py genome.fasta`

## Testler

```bash
python -m pytest
```

9 test: tam eşleşme ve konum, ters zincir, mutasyonlu gen, iki kopya, negatif örnek, kısa parça ve geçersiz dosyalar.

## Gerçek genomlarla sonuçlar

| Örnek | NCBI erişim no | Tespit edilen genler |
|---|---|---|
| *E. coli* K-12 MG1655 (negatif kontrol) | U00096.3 | Yok |
| *E. coli* EC958 kromozomu | HG941718.1 | Yok |
| *E. coli* EC958 plazmidi | HG941719.1 | blaTEM-1, dfrA17, sul1, blaCTX-M-15, tet(A) |

EC958 kromozomunda ResFinder *blaCMY-23* genini bulmuştur. Bu gen veritabanımızda olmadığı için aracımız tarafından raporlanmaz.

## Ekran görüntüleri

![Arayüz](screenshots/arayuz.png)
![K-12 sonucu](screenshots/k12.png)
![EC958 plazmid sonucu](screenshots/plazmid.png)

## Sınırlılıklar
- Yalnızca yukarıdaki genler aranır; sonuç çıkmaması bakterinin duyarlı olduğunu göstermez.
- Her gen için tek bir referans alel kullanılır.
- Nokta mutasyonlarından kaynaklanan direnç (ör. gyrA, parC) incelenmez.
- Gen varlığı fenotipik direnci garanti etmez.
- Girdi birleştirilmiş (assembled) FASTA olmalıdır; FASTQ desteklenmez.
- Araç eğitim amaçlıdır, klinik tanı için kullanılamaz.

## Proje yapısı

| Dosya | Görev |
|---|---|
| `app.py` | Web arayüzü |
| `analyzer.py` | Analiz motoru |
| `download_genes.py` | Referans genleri indirme |
| `test_analyzer.py` | Testler |
| `data/genes.fasta` | Gen veritabanı |
