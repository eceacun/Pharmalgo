# Makefile for pharmalgo projesi
# Kullanım:
#   make all        # fetch, train, predict sırayla çalıştır
#   make fetch      # sadece veri çekimi ve ön işleme yap
#   make train      # sadece model eğitimi yap
#   make predict    # küçük bir test seti (İşlenmiş verinin ilk 10 moléculasi) üzerinde tahmin ve sıralama yap
#   make clean      # geçici test dosyalarını sil
#   make help       # bu yardımı göster

.PHONY: all fetch train predict clean help

# Varsayılan hedef (istenirse make komutuyla geçersiz kılınabilir)
TARGET ?= CHEMBL220
TOP ?= 0

all: fetch train predict
	@echo "=== Tüm adımlar başarıyla tamamlandı ==="

fetch:
	@echo "=== Adım 1: Veri çekimi ve ön işleme (hedef: $(TARGET)) ==="
	python src/fetch_chembl.py --target $(TARGET)

train:
	@echo "=== Adım 2: Model eğitimi (hedef: $(TARGET)) ==="
	python src/model_train.py --target $(TARGET)

predict:
	@echo "=== Adım 3: Tahmin ve sıralama (hedef: $(TARGET)) ==="
	# İşlenmiş verinin ilk 10 satırından küçük test girdisi oluştur
	head -11 data/$(TARGET)_bioactivity.csv > data/test_input_$(TARGET).csv
	python src/predict_rank.py \
	    --input data/test_input_$(TARGET).csv \
	    --output data/test_output_$(TARGET).csv \
	    --top $(TOP) \
	    --target $(TARGET) \
	    --open
	@echo "Tahmin sonucu data/test_output_$(TARGET).csv dosyasına yazıldı ve açıldı."

clean:
	@echo "=== Geçici test dosyalarini sil ==="
	rm -f data/test_input_*.csv data/test_output_*.csv

help:
	@echo "Kullanım:"
	@echo "  make all          # Varsayılan hedef ($(TARGET)) için hele akışı"
	@echo "  make fetch TARGET=CHEMBLxxxx   # Sadece veri çekimi"
	@echo "  make train TARGET=CHEMBLxxxx   # Sadece model eğitimi"
	@echo "  make predict TARGET=CHEMBLxxxx TOP=10 # Tahmin ve sıralama (istenilen TOP değeri)"
	@echo "  make clean               # Geçici dosyaları sil"