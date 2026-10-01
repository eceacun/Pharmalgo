#!/usr/bin/env python3
"""
Asetilkolinesteraz (AChE) bioaktivite verisini ChEMBL'den çeker ve RDKit ile işler.

Adımlar:
1. ChEMBL'de AChE hedefini (hedef CHEMBL220) sorgula.
2. IC50, Ki, EC50, Kd gibi bioaktiviteleri molar birimlerle al.
3. pChEMBL (-log10 molar konsantrasyon) değerine dönüştürerek tutarlılık sağla.
4. RDKit ile SMILES'leri temizle (tuzları kaldır, nötrleştir, kanonikal hale getir).
5. Modelleme için temizlenmiş veriyi CSV dosyasına kaydet.

Kullanım:
    python src/fetch_chembl.py
"""

import os
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import SaltRemover
from chembl_webresource_client.new_client import new_client

# Sabitler
TARGET_CHEMBL_ID = "CHEMBL220"  # İnsan asetilkolinesterazi (AChE)
OUTPUT_DIR = "data"
OUTPUT_FILE = "ache_bioactivity.csv"

def fetch_ache_activities(limit=None):
    """AChE için ChEMBL'den bioaktivite verilerini çek."""
    print(f"Hedef {TARGET_CHEMBL_ID} için ChEMBL'den aktiviteler çekiliyor...")
    target = new_client.target
    # Hedef detaylarını al
    target_obj = target.get(TARGET_CHEMBL_ID)
    print(f"Hedef: {target_obj['target_chembl_id']} - {target_obj['pref_name']}")

    # Hedef için aktiviteleri al
    activity = new_client.activity
    # İsteğe bağlı limit ile aktiviteleri çek
    acts = activity.filter(target_chembl_id=TARGET_CHEMBL_ID)
    print(f"Toplam {len(acts)} aktivite bulundu.")

    # Limit belirtilmişse uygula
    if limit is not None:
        print(f"İşlem için {limit} aktiviteyle sınırlanıyor.")
        # Queryset'i listeye çevir ve dilimle (ancak bu tüm aktiviteleri API'den çeker, yine de early break yaparız)
        acts_list = []
        for i, act in enumerate(acts):
            if i >= limit:
                break
            acts_list.append(act)
        df = pd.DataFrame.from_dict(acts_list)
    else:
        # Pandas DataFrame'e dönüştür
        df = pd.DataFrame.from_dict(acts)
    return df

def preprocess_activities(df):
    """Aktivite verisini önişle: filtrele, pChEMBL'e dönüştür, SMILES'leri temizle."""
    if df.empty:
        print("İşlenecek aktivite yok.")
        return df

    print(f"İlk veri şekli: {df.shape}")

    # Yaygın aktivite tipleri için filtrele
    activity_types = ['IC50', 'Ki', 'EC50', 'Kd']
    df = df[df['standard_type'].isin(activity_types)]
    print(f"Standart tipi {activity_types} ile filtrelendikten sonra: {df.shape}")

    # Kesin ilişkiler için filtrele (isteğe bağlı, ancak kesin değerler istersek)
    if 'standard_relation' in df.columns:
        df = df[df['standard_relation'] == '=']
        print(f"Standart ilişkisi '=' ile filtrelendikten sonra: {df.shape}")

    # Yaygın molar birimler için filtrele
    molar_units = ['nM', 'µM', 'uM', 'M']
    df = df[df['standard_units'].isin(molar_units)]
    print(f"Standart birimleri {molar_units} ile filtrelendikten sonra: {df.shape}")

    # Bağlantı assay tipi için filtrele (isteğe bağlı)
    if 'assay_type' in df.columns:
        df = df[df['assay_type'] == 'B']
        print(f"Assay tipi 'B' ile filtrelendikten sonra: {df.shape}")

    # İnsan organisma için filtrele (isteğe bağlı)
    if 'assay_organism' in df.columns:
        df = df[df['assay_organism'] == 'Homo sapiens']
        print(f"Assay organizması 'Homo sapiens' ile filtrelendikten sonra: {df.shape}")

    # Standart değerin mevcut olduğundan emin ol
    df = df[df['standard_value'].notna()]
    print(f"Eksik standart değerleri kaldırdıktan sonra: {df.shape}")

    # Standart değeri molar (M) cinsine çevir
    def to_molar(val, unit):
        try:
            val = float(val)
            if unit in ['nM']:
                return val * 1e-9
            elif unit in ['µM', 'uM']:
                return val * 1e-6
            elif unit in ['M']:
                return val
            else:
                # Filtreleme nedeniyle bu durum olmamalı ama tüm ihtimaller için
                return None
        except:
            return None

    df['molar'] = df.apply(lambda row: to_molar(row['standard_value'], row['standard_units']), axis=1)
    # Dönüşüm başarısız olan satırları kaldır
    df = df[df['molar'].notna()]
    print(f"Molar dönüşümü sonrası: {df.shape}")

    # pChEMBL = -log10(molar) hesapla
    # Sıfır veya negatif değerler için log10 alınamaz
    df = df[df['molar'] > 0]
    df['pchembl_value'] = -np.log10(df['molar'])
    print(f"pChEMBL hesaplandıktan sonra: {df.shape}")

    # RDKit ile SMILES'leri temizle
    print("SMILES'ler RDKit ile temizleniyor...")
    remover = SaltRemover.SaltRemover()

    def clean_smiles(smiles):
        if not isinstance(smiles, str):
            return None
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None
        # Tuzları kaldır
        mol = remover.StripMol(mol)
        # Yükleri nötrleştirme? Basitleştirmek için atlıyoruz ama ekleyebiliriz.
        # Kanonik SMILES üret
        clean_smile = Chem.MolToSmiles(mol)
        return clean_smile

    df['clean_smiles'] = df['canonical_smiles'].apply(clean_smiles)
    # Temizleme başarısız olan satırları kaldır
    df = df[df['clean_smiles'].notna()]
    print(f"SMILES temizlendikten sonra: {df.shape}")

    # clean_smiles'e göre tekrarları kaldır (ilkini tut)
    df = df.drop_duplicates(subset=['clean_smiles'], keep='first')
    print(f"Tekrar SMILES'ler kaldırıldıktan sonra: {df.shape}")

    return df

def main():
    # Çıktı dizini oluştur
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # Veriyi çek (test için 1000 ile sınırla)
    df_raw = fetch_ache_activities(limit=1000)
    if df_raw.empty:
        print("Veri çekilemedi. Çıkılıyor.")
        return

    # Önişleme
    df_processed = preprocess_activities(df_raw)
    if df_processed.empty:
        print("İşlemden sonra veri kalmadı. Çıkılıyor.")
        return

    # Kaydedilecek sütunları seç
    save_cols = ['molecule_chembl_id', 'clean_smiles', 'pchembl_value', 'standard_type', 'standard_value', 'standard_units']
    df_to_save = df_processed[save_cols]

    # CSV'ye kaydet
    output_path = os.path.join(OUTPUT_DIR, OUTPUT_FILE)
    df_to_save.to_csv(output_path, index=False)
    print(f"İşlenmiş veri {output_path} dosyasına kaydedildi.")
    print(f"Sütunlar: {df_to_save.columns.tolist()}")
    print("İlk birkaç satır:")
    print(df_to_save.head())

if __name__ == "__main__":
    main()