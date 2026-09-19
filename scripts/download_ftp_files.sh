#!/bin/bash

###############################################################################
# Script para descargar archivos de FTP con reintentos y validación de checksum
# 
# Uso:
#   ./download_ftp_files.sh <archivo_lista> <directorio_descarga>
#
# Formato del archivo_lista:
#   URL    [TAB]    MD5_CHECKSUM
#   Ejemplo:
#   ftp://example.com/file1.tar.gz    d41d8cd98f00b204e9800998ecf8427e
#
# Si no hay MD5, la línea puede contener solo la URL
###############################################################################

set -o pipefail

# Color para outputs
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Configuración
MAX_RETRIES=3
TIMEOUT=300

# Variables de seguimiento
declare -a FAILED_FILES=()
declare -a FAILED_URLS=()
declare -a FAILED_ERRORS=()
TOTAL_FILES=0
DOWNLOADED_FILES=0
FAILED_COUNT=0

###############################################################################
# Funciones
###############################################################################

print_usage() {
    echo "Uso: $0 <archivo_lista> <directorio_descarga>"
    echo ""
    echo "Parámetros:"
    echo "  archivo_lista          Archivo con lista de URLs y MD5 (separados por TAB)"
    echo "  directorio_descarga    Directorio donde guardar los archivos"
    echo ""
    echo "Formato del archivo_lista:"
    echo "  URL [TAB] MD5"
    echo "  Ej: ftp://example.com/file.tar.gz    d41d8cd98f00b204e9800998ecf8427e"
    exit 1
}

log_info() {
    echo -e "${GREEN}[INFO]${NC} $1"
}

log_warn() {
    echo -e "${YELLOW}[WARN]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Obtener nombre del archivo desde la URL
get_filename_from_url() {
    local url="$1"
    basename "$url" | cut -d'?' -f1
}

# Descargar archivo con reintentos
download_file() {
    local url="$1"
    local output_dir="$2"
    local expected_md5="$3"
    local filename=$(get_filename_from_url "$url")
    local output_path="$output_dir/$filename"
    local attempt=1
    
    log_info "Descargando: $filename (Intento 1/$MAX_RETRIES)"
    
    while [ $attempt -le $MAX_RETRIES ]; do
        # Crear archivo temporal con nombre único
        local temp_file="${output_path}.tmp.${RANDOM}"
        
        # Intentar descargar
        if wget -q --timeout=$TIMEOUT -O "$temp_file" "$url" 2>/dev/null; then
            # Verificar si el archivo tiene contenido
            if [ -s "$temp_file" ]; then
                # Si hay checksum, verificarlo
                if [ -n "$expected_md5" ]; then
                    local calculated_md5=$(md5sum "$temp_file" | awk '{print $1}')
                    if [ "$calculated_md5" = "$expected_md5" ]; then
                        mv "$temp_file" "$output_path"
                        log_info "✓ Descarga completada: $filename (MD5 válido)"
                        return 0
                    else
                        log_warn "MD5 inválido en intento $attempt: $filename"
                        log_warn "  Esperado: $expected_md5"
                        log_warn "  Obtenido: $calculated_md5"
                        rm -f "$temp_file"
                    fi
                else
                    # Sin checksum, aceptar la descarga
                    mv "$temp_file" "$output_path"
                    log_info "✓ Descarga completada: $filename"
                    return 0
                fi
            else
                log_warn "Archivo descargado está vacío (intento $attempt): $filename"
                rm -f "$temp_file"
            fi
        else
            local exit_code=$?
            log_warn "Error en descarga (intento $attempt): $filename (wget error: $exit_code)"
            rm -f "$temp_file"
        fi
        
        # Incrementar intento
        attempt=$((attempt + 1))
        
        # Si hay más intentos, esperar antes de reintentar
        if [ $attempt -le $MAX_RETRIES ]; then
            log_warn "Reintentando en 5 segundos..."
            sleep 5
        fi
    done
    
    # Se agotaron los reintentos
    log_error "✗ Falló descarga después de $MAX_RETRIES intentos: $filename"
    return 1
}

# Verificar integridad de archivos descargados
verify_downloads() {
    local output_dir="$1"
    local list_file="$2"
    
    log_info "Verificando integridad de descargas..."
    
    local current_line=0
    while IFS=$'\t' read -r url md5; do
        current_line=$((current_line + 1))
        
        # Saltar líneas vacías y comentarios
        [[ -z "$url" || "$url" == \#* ]] && continue
        
        # Eliminar espacios en blanco
        url=$(echo "$url" | xargs)
        md5=$(echo "$md5" | xargs)
        
        local filename=$(get_filename_from_url "$url")
        local filepath="$output_dir/$filename"
        
        # Verificar si el archivo existe
        if [ ! -f "$filepath" ]; then
            log_error "Archivo no encontrado: $filename"
            FAILED_FILES+=("$filename")
            FAILED_URLS+=("$url")
            FAILED_ERRORS+=("Archivo no encontrado después de descarga")
            FAILED_COUNT=$((FAILED_COUNT + 1))
        elif [ -n "$md5" ]; then
            # Verificar MD5 si está disponible
            local calculated_md5=$(md5sum "$filepath" | awk '{print $1}')
            if [ "$calculated_md5" = "$md5" ]; then
                log_info "✓ Verificado: $filename"
            else
                log_error "MD5 inválido: $filename"
                log_error "  Esperado: $md5"
                log_error "  Obtenido: $calculated_md5"
                FAILED_FILES+=("$filename")
                FAILED_URLS+=("$url")
                FAILED_ERRORS+=("MD5 checksum mismatch")
                FAILED_COUNT=$((FAILED_COUNT + 1))
            fi
        else
            log_info "✓ Verificado: $filename (sin MD5)"
        fi
    done < "$list_file"
}

# Mostrar resumen final
print_summary() {
    echo ""
    echo "=========================================="
    echo "RESUMEN DE DESCARGA"
    echo "=========================================="
    echo "Total de archivos: $TOTAL_FILES"
    echo -e "Descargados correctamente: ${GREEN}$DOWNLOADED_FILES${NC}"
    echo -e "Errores: ${RED}$FAILED_COUNT${NC}"
    echo ""
    
    if [ $FAILED_COUNT -gt 0 ]; then
        echo -e "${RED}ARCHIVOS NO DESCARGADOS O CON ERROR:${NC}"
        for i in "${!FAILED_FILES[@]}"; do
            echo "  • ${FAILED_FILES[$i]}"
            echo "    URL: ${FAILED_URLS[$i]}"
            echo "    Error: ${FAILED_ERRORS[$i]}"
        done
        echo ""
        return 1
    else
        echo -e "${GREEN}✓ Todas las descargas completadas exitosamente${NC}"
        return 0
    fi
}

###############################################################################
# Main
###############################################################################

# Validar argumentos
if [ $# -ne 2 ]; then
    print_usage
fi

LIST_FILE="$1"
DOWNLOAD_DIR="$2"

# Validar que el archivo de lista existe
if [ ! -f "$LIST_FILE" ]; then
    log_error "Archivo de lista no encontrado: $LIST_FILE"
    exit 1
fi

# Crear directorio de descarga si no existe
if [ ! -d "$DOWNLOAD_DIR" ]; then
    log_info "Creando directorio: $DOWNLOAD_DIR"
    mkdir -p "$DOWNLOAD_DIR"
    if [ $? -ne 0 ]; then
        log_error "No se pudo crear el directorio: $DOWNLOAD_DIR"
        exit 1
    fi
fi

log_info "Iniciando descargas..."
log_info "Archivo de lista: $LIST_FILE"
log_info "Directorio destino: $DOWNLOAD_DIR"
log_info "Máximo de reintentos por archivo: $MAX_RETRIES"
echo ""

# Contar líneas válidas
while IFS=$'\t' read -r url md5; do
    [[ -z "$url" || "$url" == \#* ]] && continue
    TOTAL_FILES=$((TOTAL_FILES + 1))
done < "$LIST_FILE"

log_info "Total de archivos a descargar: $TOTAL_FILES"
echo ""

# Procesar cada línea del archivo de lista
line_number=0
while IFS=$'\t' read -r url md5; do
    line_number=$((line_number + 1))
    
    # Saltar líneas vacías y comentarios
    [[ -z "$url" || "$url" == \#* ]] && continue
    
    # Eliminar espacios en blanco
    url=$(echo "$url" | xargs)
    md5=$(echo "$md5" | xargs)
    
    # Descargar archivo
    if download_file "$url" "$DOWNLOAD_DIR" "$md5"; then
        DOWNLOADED_FILES=$((DOWNLOADED_FILES + 1))
    else
        local filename=$(get_filename_from_url "$url")
        FAILED_FILES+=("$filename")
        FAILED_URLS+=("$url")
        FAILED_ERRORS+=("No se pudo descargar después de $MAX_RETRIES intentos")
        FAILED_COUNT=$((FAILED_COUNT + 1))
    fi
    
    echo ""
done < "$LIST_FILE"

# Verificar integridad de archivos descargados
verify_downloads "$DOWNLOAD_DIR" "$LIST_FILE"

# Mostrar resumen
print_summary
exit_code=$?

exit $exit_code
