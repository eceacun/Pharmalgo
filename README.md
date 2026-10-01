# Pharmalgo: Yapay Zekâ Destekli İlaç Keşfi Platformu

Bu proje, yapay zekâ ile ilaç keşfi sürecini hızlandırmayı amaçlar. Hedef proteinle uyuşma olasılığı yüksek olan molekülleri önceden tahmin ederek laboratuvar deneylerinin sayısını azaltır.

## Özellikler

- ChEMBL'den bioaktivite verisi çekme
- RDKit ile moleküler özellik çıkarımı (Morgan parmak izi)
- Makine öğrenmesi modeli ile aktivite tahmini (Random Forest regresyonu)
- Tahmini pChEMBL değerine göre molekülleri sıralama komut satırı aracı

## Klasör Yapısı

```
pharmalgo/
├── data/                 # Ham ve işlenmiş veri dosyaları
├── models/               # Eğitilmiş model ve ölçekleyici dosyaları
├── notebooks/            # Jupyter defterleri (gelecek kullanım için)
├── src/                  # Kaynak kodlar
│   ├── fetch_chembl.py   # ChEMBL'den veri çekme ve işleme
│   ├── model_train.py    # Model eğitimi
│   └── predict_rank.py   # Molekül sıralama aracı
├── tests/                # Test dosyaları (gelecek kullanım için)
├── environment.yml       # Conda ortam dosyası
└── README.md             # Bu dosya
```

## Kurulum

1. **Conda Ortamını Oluşturun**:
   ```bash
   conda env create -f environment.yml
   conda activate pharmalgo
   ```

2. **Gerekli Paketlerin Yüklendiğinden Emin olun**:
   Ortam dosyası zRDKit, pandas, scikit-learn, PyTorch, PyTorch Geometric, DeepChem ve diğerleri içerir.

## Kullanım

### 1. Veri Çekme ve İşleme

AChE (asetilkolinesteraz) için ChEMBL'den veri çekmek ve işlemek:

```bash
python src/fetch_chembl.py
```

Bu script, `data/ache_bioactivity.csv` dosyasını oluşturur.

### 2. Model Eğitimi

İndirilen veriyle Random Forest regresyon modelini eğitmek:

```bash
python src/model_train.py
```

Bu script, `models/ache_rf_model.joblib` ve `models/ache_scaler.joblib` dosyalarını oluşturur.

### 3. Molekül Sıralama

Yeni bir molekülü setini tahmini pChEMBL değerine göre sıralamak:

```bash
python src/predict_rank.py --input candidate_molecules.csv --output ranked_molecules.csv --top 20
```

- `--input`: SMILES sütunu içeren CSV dosyası (sütun adı 'smiles' veya 'clean_smiles' olmalı)
- `--output`: Sıralanmış molekülleri içeren CSV dosyası
- `--top`: En iyi kaç molekülü gösterilecek (varsayılan: 10)
- `--model`: Model dosyası yolu (varsayılan: `models/ache_rf_model.joblib`)
- `--scaler`: Ölçekleyici dosyası yolu (varsayılan: `models/ache_scaler.joblib`)

## Örnek

İndirilen veri setinin ilk 10 molekülünü sıralamak için:

```bash
head -11 data/ache_bioactivity.csv > data/test_candidates.csv
python src/predict_rank.py --input data/test_candidates.csv --output data/ranked_test.csv --top 5
```

## Notlar

- Bu bir MVP (Minimum Viable Product) olup, gerçek ilaç keşfi projeleri için daha kapsamlı veri setleri, daha karmaşık modeller (graf tabanlı derin öğrenme vb.) ve entegrasyonlar (docking, yapısal filtreleme vb.) gerekmektedir.
- Modelin Performansı: Eğitim setinde R^2 = 0.9188, test setinde R^2 = 0.6201. Bu sonuçlar, veri setinin sınırlı boyutu ve özellik seçimiyle ilgili olabilir.
- Güvenli Kullanım: Tahminler sadece估计 values olup, laboratuvar doğrulaması gerekir.

## Gelecek Adımlar

- Farklı hedef proteinler için modeller eğitimi (modeli hedef protéine göre dinamik olarak yükleme).
- Daha iyi özellik çıkarımı (topolojik parmak izleri, moleküler tanımlayıcılar, graf özellikleri).
- Daha ileri modeller (Derin öğrenme, graf sinir ağları).
- ZINC veya benzeri kütüphanelerden molekül çekimi ve virtual screening entegrasyonu.
- Web tabanlı bir arayüz veya API geliştirme (SaaS platformu için temel).

## Lisans

Bu proje eğitim ve araştırma amaçlıdır. Lisans bilgileri ileride eklenecektir.

## İletişim

Proje kurucusu: [İsminiz]
E-mail: [e-posta adresiniz]