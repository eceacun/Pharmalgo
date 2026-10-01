import joblib
import numpy as np
import os

MODEL_PATH   = "models/ache_rf_model.joblib"
SCALER_PATH  = "models/ache_scaler.joblib"

def inspect():
    # Dosya varlığı
    if not os.path.isfile(MODEL_PATH):
        raise FileNotFoundError(f"Model dosyası bulunamadı: {MODEL_PATH}")
    if not os.path.isfile(SCALER_PATH):
        raise FileNotFoundError(f"Scaler dosyası bulunamadı: {SCALER_PATH}")

    # Yükleme
    model = joblib.load(MODEL_PATH)
    scaler = joblib.load(SCALER_PATH)

    # === Model Bilgileri ===
    print("\n=== MODEL ===")
    print(f"Tip               : {type(model).__name__}")
    print(f"Ağaç sayısı       : {getattr(model, 'n_estimators', 'N/A')}")
    print(f"Maks. derinlik    : {getattr(model, 'max_depth', 'N/A')}")
    print(f"Özellik sayısı    : {getattr(model, 'n_features_in_', 'N/A')}")
    if hasattr(model, "feature_importances_"):
        imp = model.feature_importances_
        print(f"Özellik önemi (ilk 10): {np.round(imp[:10], 6)}")
        print(f"Özellik önemi toplamı : {imp.sum():.6f}")

    # === Scaler Bilgileri ===
    print("\n=== SCALER ===")
    print(f"Tip               : {type(scaler).__name__}")
    print(f"Ortalama (mean_)  : {np.round(scaler.mean_, 6)}")
    print(f"Ölçek (scale_)    : {np.round(scaler.scale_, 6)}")
    if hasattr(scaler, "var_"):
        print(f"Varyans (var_)    : {np.round(scaler.var_, 6)}")

if __name__ == "__main__":
    inspect()
