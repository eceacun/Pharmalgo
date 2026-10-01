#!/usr/bin/env python3
"""
Eğitilmiş model kullanarak molekülleri tahmini pChEMBL değerine göre sıralar.
Kullanım:
    python src/predict_rank.py --input candidate_molecules.csv --output ranked.csv --top 10 --target CHEMBL220

Argümanlar:
    --input   : Girdi CSV dosyası (SMILES sütunu adı 'smiles' veya 'clean_smiles' olmalı)
    --output  : Çıktı CSV dosyası (sıralanmış molekülleri ve tahmini pChEMBL içerir)
    --top     : En iyi kaç molekülü gösterilecek (varsayılan: 10). 0 veya negatif değer tüm molekülleri sıralı şekilde gösterir.
    --target  : Hedef ChEMBL ID (model ve scaleri yüklemek için kullanılır, varsayılan: CHEMBL220)
    --model   : Model dosyası yolu (opsiyonel, varsayılan: models/<target>_rf_model.joblib)
    --scaler  : Ölçekleyici dosyası yolu (opsiyonel, varsayılan: models/<target>_scaler.joblib)
    --open    : Çıktı dosyası oluşturulduktan sonra varsayılan uygulamada açar (opsiyonel)
"""
import os
import argparse
import pandas as pd
import numpy as np
import webbrowser
from rdkit import Chem
from rdkit.Chem import AllChem
import joblib

def load_model_scaler(model_path, scaler_path):
    """Eğitilmiş model ve ölçekleyiciyi yükle."""
    print(f"Model yükleniyor: {model_path}")
    model = joblib.load(model_path)
    print(f"Ölçekleyici yükleniyor: {scaler_path}")
    scaler = joblib.load(scaler_path)
    return model, scaler

def featurize_smiles(smiles_list, radius=2, n_bits=2048):
    """SMILES listesinden Morgan parmak izi özelliklerini çıkar."""
    print(f"Morgan parmak izi hesaplanıyor (radius={radius}, n_bits={n_bits})...")
    fps = []
    for smi in smiles_list:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            # Geçersiz SMILES için sıfır vektör
            fps.append([0] * n_bits)
        else:
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
            fps.append(list(fp))
    fps_array = np.array(fps, dtype=np.float32)
    print(f"Özellik matrisi şekli: {fps_array.shape}")
    return fps_array

def main():
    parser = argparse.ArgumentParser(description='Molekülleri tahmini pChEMBL değerine göre sırala.')
    parser.add_argument('--input', required=True, help='Girdi CSV dosyası (SMILES sütunu içermeli)')
    parser.add_argument('--output', required=True, help='Çıktı CSV dosyası (sıralanmış molekülleri ve tahmini pChEMBL içerir)')
    parser.add_argument('--top', type=int, default=10, help='En iyi kaç molekülü gösterilecek (varsayılan: 10). 0 veya negatif değer tüm molekülleri sıralı şekilde gösterir.')
    parser.add_argument('--target', default='CHEMBL220', help='Hedef ChEMBL ID (model ve scaleri yüklemek için kullanılır, varsayılan: CHEMBL220)')
    parser.add_argument('--model', default=None, help='Model dosyası yolu (opsiyonel, varsayılan: models/<target>_rf_model.joblib)')
    parser.add_argument('--scaler', default=None, help='Ölçekleyici dosyası yolu (opsiyonel, varsayılan: models/<target>_scaler.joblib)')
    parser.add_argument('--open', action='store_true', help='Çıktı dosyası oluşturulduktan sonra varsayılan uygulamada açar')
    args = parser.parse_args()

    # Model ve scaler yollarını belirle
    if args.model is None:
        args.model = os.path.join("models", f"{args.target}_rf_model.joblib")
    if args.scaler is None:
        args.scaler = os.path.join("models", f"{args.target}_scaler.joblib")

    # Model ve ölçekleyiciyi yükle
    model, scaler = load_model_scaler(args.model, args.scaler)

    # Girdi verisini yükle
    print(f"Girdi yükleniyor: {args.input}")
    df_input = pd.read_csv(args.input)
    # SMILES sütununu belirle: 'smiles' veya 'clean_smiles' olabilir
    if 'smiles' in df_input.columns:
        smiles_col = 'smiles'
    elif 'clean_smiles' in df_input.columns:
        smiles_col = 'clean_smiles'
    else:
        raise ValueError("Girdi dosyasında 'smiles' veya 'clean_smiles' sütunu bulunamadı.")

    smiles_list = df_input[smiles_col].tolist()
    print(f"{len(smiles_list)} molekül okundu.")

    # Özellik çıkarımı
    X = featurize_smiles(smiles_list)

    # Özellikleri ölçekle
    print("Özellikler ölçekleniyor...")
    X_scaled = scaler.transform(X)

    # Tahmin yap
    print("Tahminler hesaplanıyor...")
    predicted_pchembl = model.predict(X_scaled)

    # Sonuçları birleştir
    df_input['predicted_pchembl'] = predicted_pchembl
    # Tahmini pChEMBL azalan şekilde sırala
    df_sorted = df_input.sort_values(by='predicted_pchembl', ascending=False)

    # En iyi N molekülü al (0 veya negatifse tümünü al)
    if args.top > 0:
        df_top = df_sorted.head(args.top)
    else:
        df_top = df_sorted

    # Çıktıyı kaydet
    print(f"Sonuçlar kaydediliyor: {args.output}")
    # Sadece gereken sütunları seç: molecule_id (varsa), smiles, predicted_pchembl
    output_cols = []
    if 'molecule_chembl_id' in df_top.columns:
        output_cols.append('molecule_chembl_id')
    elif 'molecule_id' in df_top.columns:
        output_cols.append('molecule_id')
    output_cols.extend([smiles_col, 'predicted_pchembl'])
    df_top[output_cols].to_csv(args.output, index=False)

    print(f"En iyi {args.top if args.top > 0 else 'tüm'} molekül:")
    print(df_top[output_cols].to_string(index=False))

    # İsteğe bağlı olarak çıktı dosyasını aç
    if args.open:
        abs_path = os.path.abspath(args.output)
        print(f"Çıktı dosyası açılıyor: {abs_path}")
        # file:// URL şeklinde webbrowser ile aç
        webbrowser.open(f'file://{abs_path}')

if __name__ == "__main__":
    main()