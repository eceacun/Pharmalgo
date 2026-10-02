# Hem Mac (M1/ARM) hem Windows (Intel/AMD) için çalışan conda tabanlı imaj
FROM condaforge/miniforge3:latest

# Konteyner içindeki çalışma klasörü
WORKDIR /workspace

# Önce sadece environment.yml'yi kopyala (build önbelleğinden yararlanmak için)
COPY environment.yml .

# Kütüphaneleri environment.yml'ye göre kur ve gereksiz dosyaları temizle
RUN conda env update -n base -f environment.yml && conda clean -afy