#!/usr/bin/env python3
"""
Belirtilen hedef protein için Random Forest regresyon modeli eğitir.

Adımlar:
1. İşlenmiş veriyi yükle (data/<target>_bioactivity.csv)
2. SMILES'den Morgan parmak izi özelliklerini çıkar
3. Veriyi eğitim ve test setlerine böl
4. Random Forest regresyon modeli eğit
5. Modeli değerlendir (R^2, RMSE)
6. Modeli ve ölçekleyiciyi disk üzerinde kaydet

Kullanım:
    python src/model_train.py --target CHEMBL220

Argümanlar:
    --target   : ChEMBL hedef ID (varsayılan: CHEMBL220)
"""

import os
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import r2_score, mean_squared_error
from sklearn.preprocessing import StandardScaler
import joblib

def load_data(target):
    """Veri setini yükle ve temel kontrolleri yap."""
    data_path = os.path.join("data", f"{target}_bioactivity.csv")
    print(f"Veri yükleniyor: {data_path}")
    df = pd.read_csv(data_path)
    print(f"Veri seti boyutu: {df.shape}")
    print(f"Sütunlar: {df.columns.tolist()}")
    print("\nİlk 5 satır:")
    print(df.head())
    print("\npChEMBL değeri istatistikleri:")
    print(df['pchembl_value'].describe())
    return df

def featurize_smiles(df, smiles_col='clean_smiles', radius=2, n_bits=2048):
    """SMILES'den Morgan parmak izi özelliklerini çıkar."""
    print(f"Morgan parmak izi hesaplanıyor (radius={radius}, n_bits={n_bits})...")
    fps = []
    for smi in df[smiles_col]:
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

def train_model(X, y):
    """Random Forest regresyon modelini eğit."""
    print("Veri eğitim ve test setlerine bölünüyor (%80 train, %20 test)...")
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.2, random_state=42
    )
    print(f"Eğitim seti: {X_train.shape}, Test seti: {X_test.shape}")

    print("StandardScaler ile özellikler ölçekleniyor...")
    scaler = StandardScaler()
    X_train_scaled = scaler.fit_transform(X_train)
    X_test_scaled = scaler.transform(X_test)

    print("Random Forest regresyon modeli eğitiliyor...")
    rf = RandomForestRegressor(
        n_estimators=100,
        max_depth=None,
        min_samples_split=2,
        min_samples_leaf=1,
        random_state=42,
        n_jobs=-1
    )
    rf.fit(X_train_scaled, y_train)

    print("Model değerlendiriliyor...")
    y_pred_train = rf.predict(X_train_scaled)
    y_pred_test = rf.predict(X_test_scaled)

    r2_train = r2_score(y_train, y_pred_train)
    r2_test = r2_score(y_test, y_pred_test)
    rmse_train = np.sqrt(mean_squared_error(y_train, y_pred_train))
    rmse_test = np.sqrt(mean_squared_error(y_test, y_pred_test))

    print(f"Eğitim R^2: {r2_train:.4f}")
    print(f"Test R^2: {r2_test:.4f}")
    print(f"Eğitim RMSE: {rmse_train:.4f}")
    print(f"Test RMSE: {rmse_test:.4f}")

    return rf, scaler, (X_train, X_test, y_train, y_test)

def save_model(model, scaler, target):
    """Modeli ve ölçekleyiciyi disk üzerinde kaydet."""
    os.makedirs("models", exist_ok=True)
    model_path = os.path.join("models", f"{target}_rf_model.joblib")
    scaler_path = os.path.join("models", f"{target}_scaler.joblib")
    joblib.dump(model, model_path)
    joblib.dump(scaler, scaler_path)
    print(f"Model kaydedildi: {model_path}")
    print(f"Ölçekleyici kaydedildi: {scaler_path}")

def main():
    import argparse
    parser = argparse.ArgumentParser(description='Belirtilen hedef protein için Random Forest regresyon modeli eğitir.')
    parser.add_argument('--target', default='CHEMBL220', help='ChEMBL hedef ID (varsayılan: CHEMBL220)')
    args = parser.parse_args()

    # 1. Veri yükle
    df = load_data(args.target)

    # 2. Özellik çıkarımı
    X = featurize_smiles(df)
    y = df['pchembl_value'].values

    # 3. Model eğitimi
    model, scaler, _ = train_model(X, y)

    # 4. Modeli kaydet
    save_model(model, scaler, args.target)

    print("\nEğitim tamamlandı!")

if __name__ == "__main__":
    main()