#!/usr/bin/env python3
"""
Belirtilen hedef protein için kaydedilmiş model ve scaler dosyalarını yükler ve
en önemli özelliklerini ekrana basar.
"""

import os
import joblib
import numpy as np
import argparse

def inspect(target):
    model_path = os.path.join("models", f"{target}_rf_model.joblib")
    scaler_path = os.path.join("models", f"{target}_scaler.joblib")

    # Dosya varlığı
    if not os.path.isfile(model_path):
        raise FileNotFoundError(f"Model dosyası bulunamadı: {model_path}")
    if not os.path.isfile(scaler_path):
        raise FileNotFoundError(f"Scaler dosyası bulunamadı: {scaler_path}")

    # Yükleme
    model = joblib.load(model_path)
    scaler = joblib.load(scaler_path)

    # === Model Bilgileri ===
    print(f"\n=== MODEL (hedef: {target}) ===")
    print(f"Tip               : {type(model).__name__}")
    print(f"Ağaç sayısı       : {getattr(model, 'n_estimators', 'N/A')}")
    print(f"Maks. derinlik    : {getattr(model, 'max_depth', 'N/A')}")
    print(f"Özellik sayısı    : {getattr(model, 'n_features_in_', 'N/A')}")
    if hasattr(model, "feature_importances_"):
        imp = model.feature_importances_
        print(f"Özellik önemi (ilk 10): {np.round(imp[:10], 6)}")
        print(f"Özellik önemi toplamı : {imp.sum():.6f}")

    # === Scaler Bilgileri ===
    print(f"\n=== SCALER (hedef: {target}) ===")
    print(f"Tip               : {type(scaler).__name__}")
    print(f"Ortalama (mean_)  : {np.round(scaler.mean_, 6)}")
    print(f"Ölçek (scale_)    : {np.round(scaler.scale_, 6)}")
    if hasattr(scaler, "var_"):
        print(f"Varyans (var_)    : {np.round(scaler.var_, 6)}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Model ve scaler dosyalarını incele.')
    parser.add_argument('--target', default='CHEMBL220', help='Hedef ChEMBL ID (varsayılan: CHEMBL220)')
    args = parser.parse_args()
    inspect(args.target)