# Pharmalgo: Yapay Zekâ Destekli İlaç Keşfi Platformu

Bu proje, yapay zekâ ile ilaç keşfi sürecini hızlandırmayı amaçlar. Belirtilen hedef proteinle uyuşma olasılığı yüksek olan molekülleri önceden tahmin ederek laboratuvar deneylerinin sayısını azaltır.

## Özellikler

- ChEMBL'den belirtilen hedef protein için bioaktivite verisi çekme
- RDKit ile moleküler özellik çıkarımı (Morgan parmak izi)
- Makine öğrenmesi modeli ile aktivite tahmini (Random Forest regresyonu)
- Tahmini pChEMBL değerine göre molekülleri sıralama komut satırı aracı
- Hedef‑bağımsız çalıştırma: aynı komut setiyle farklı proteinler için veri çekimi, model eğitimi ve tahmin yapılabilir

## Klasör Yapısı

```
pharmalgo/
├── data/                 # Ham ve işlenmiş veri dosyaları (hedef_bioactivity.csv)
├── models/               # Eğitilmiş model ve ölçekleyici dosyaları (hedef_rf_model.joblib, hedef_scaler.joblib)
├─ notebooks/            # Jupyter defterleri (gelecek kullanım için)
├── src/                  # Kaynak kodlar
│   ├── fetch_chembl.py   # ChEMBL'den veri çekme ve işleme (--target argümanı)
│   ├── model_train.py    # Model eğitimi (--target argümanı)
│   └── predict_rank.py   # Molekül sıralama aracı (--target ve --open argümanları)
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

Genel kullanım şu şekilde olduğu için `<TARGET>` yerine istediğiniz ChEMBL hedef ID’sini yazın (ör. `CHEMBL220` for AChE, `CHEMBL231` for COX‑2, vb.).

### 1. Veri Çekme ve İşleme

Belirtilen hedef protein için ChEMBL'den veri çekmek ve ön işlemek:

```bash
python src/fetch_chembl.py --target <TARGET>
```

Bu script, `data/<TARGET>_bioactivity.csv` dosyasını oluşturur.

### 2. Model Eğitimi

İndirilen veriyle Random Forest regresyon modeli eğitmek:

```bash
python src/model_train.py --target <TARGET>
```

Bu script, `models/<TARGET>_rf_model.joblib` ve `models/<TARGET>_scaler.joblib` dosyalarını oluşturur.

### 3. Molekül Sıralama

Yeni bir molekül setini tahmini pChEMBL değerine göre sıralamak:

```bash
python src/predict_rank.py \
    --input candidate_molecules.csv \
    --output ranked_molecules.csv \
    --top 20 \
    --target <TARGET>
```

- `--input`: SMILES sütunu içeren CSV dosyası (sütun adı 'smiles' veya 'clean_smiles' olmalı)
- `--output`: Sıralanmış molekülleri içeren CSV dosyası
- `--top`: En iyi kaç molekülü gösterilecek (varsayılan: 10)
- `--model`: Model dosyası yolu (opsiyonel, varsayılan: `models/<TARGET>_rf_model.joblib`)
- `--scaler`: Ölçekleyici dosyası yolu (opsiyonel, varsayılan: `models/<TARGET>_scaler.joblib`)
- `--open` (opsiyonel): Çıktı dosyası oluşturulduktan sonra varsayılan uygulamada açar (çapraz platform)

## Örnek

AChE (CHEMBL220) için veri setinin ilk 10 molekülünü sıralamak için:

```bash
head -11 data/CHEMBL220_bioactivity.csv > data/test_candidates.csv
python src/predict_rank.py --input data/test_candidates.csv --output data/ranked_test.csv --top 5 --target CHEMBL220
```

## Notlar

- Bu bir MVP (Minimum Viable Product) olup, gerçek ilaç keşfi projeleri için daha kapsamlı veri setleri, daha karmaşık modeller (graf tabanlı derin öğrenme vb.) ve entegrasyonlar (docking, yapısal filtreleme vb.) gerekmektedir.
- Modelin Performansı (AChE için): Eğitim setinde R^2 = 0.9188, test setinde R^2 = 0.6201. Bu sonuçlar, veri setinin sınırlı boyotu ve özellik seçimiyle ilgili olabilir.
- Güvenli Kullanım: Tahminler sadece tahmini değerler olup, laboratuvar doğrulaması gerekir.

## Gelecek Adımlar

- Farklı hedef proteinler için modeller eğitimi (modeli hedef protéine göre dinamik olarak yükleme – zaten `--target` argümanıyla destekleniyor).
- Daha iyi özellik çıkarımı (topolojik parmak izleri, moleküler tanımlayıcılar, graf özellikleri).
- Daha ileri modeller (Derin öğrenme, graf sinir ağları).
- ZINC veya benzeri kütüphanelerden molekül çekimi ve virtual screening entegrasyonu.
- Web tabanlı bir arayüz veya API geliştirme (SaaS platformu için temel).

## Lisans

Bu proje eğitim ve araştırma amaçlıdır.

## 👩‍💻 Geliştirici

**Ece Acun**
* GitHub: [@eceacun](https://github.com/eceacun)
* E-posta: eceacun05@gmail.com
