#!/usr/bin/env bash

# Install: copy AMUSE coupling code from Torch into separate FLASH and AMUSE
# repositories.

# Parameters set by developers
FLASH_VERSION="4.6.2"
FLASH_TORCH_VERSION="2026-12-updated-abortFlash"
# Update FLASH_TORCH_VERSION whenever changes to Torch require FLASH
# to be re-extracted from the original source archive, for example
# if a file is moved or deleted from the FLASH source.
# Use a unique, descriptive identifier for each change.

# Check if directories are set and remove trailing /
if [[ -z "$TORCH_DIR" ]]; then
    echo "Error: TORCH_DIR is not set" >&2
    exit 1
fi
if [[ -z "$FLASH_DIR" ]]; then
    echo "Error: FLASH_DIR is not set" >&2
    exit 1
fi

FLASH_DIR="${FLASH_DIR%/}"
TORCH_DIR="${TORCH_DIR%/}"

# To check when flash was last extracted
FLASH_TORCH_FILE="$FLASH_DIR/.torch_flash_version"
FLASH_TORCH_INSTALLED="unknown"
if [[ -f "$FLASH_TORCH_FILE" ]]; then
    FLASH_TORCH_INSTALLED=$(cat "$FLASH_TORCH_FILE")
fi

# Input arguments
EXTRACT_FLASH=false
FLASH_TAR="${FLASH_TAR:-$(dirname "$FLASH_DIR")/FLASH${FLASH_VERSION}.tar.gz}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --extract-flash)
            EXTRACT_FLASH=true
            shift
            ;;
        --flash-tar)
            if [[ $# -lt 2 || "$2" == -* ]]; then
                echo "Error: --flash-tar requires a path" >&2
                exit 1
            fi
            FLASH_TAR="$2"
            shift 2
            ;;
        -h|--help)
            echo "Usage: $0 [OPTIONS]"
            echo ""
            echo "Options:"
            echo "  --extract-flash     Re-extract the FLASH source"
            echo "  --flash-tar PATH    Path to FLASH${FLASH_VERSION}.tar.gz (default: \$FLASH_DIR/../FLASH${FLASH_VERSION}.tar.gz)"
            echo "  -h, --help          Show this message"
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

if ! $EXTRACT_FLASH; then
    if [[ "$FLASH_TORCH_INSTALLED" != "$FLASH_TORCH_VERSION" ]]; then
        echo ""
        echo "WARNING: A recent change to Torch updated the FLASH file structure!"
        echo "A clean FLASH install is recommended"
        echo "Reason: $FLASH_TORCH_VERSION"
        echo ""
        echo "To install a clean FLASH source, run:"
        echo "  $0 --extract-flash"
        echo ""

        while true; do
            read -p "Continue anyway? [y/n] " yn
            case $yn in
                [Yy]* ) break;;
                [Nn]* ) exit;;
                * ) echo "Please answer y (yes) or n (no).";;
            esac
        done
    fi
fi

#echo "Got AMUSE_DIR: $AMUSE_DIR"
echo "Got FLASH_DIR: $FLASH_DIR"
echo "Got TORCH_DIR: $TORCH_DIR"

FLASH_BACKUP="${FLASH_DIR}.backup.$(date +%Y%m%d)"
if $EXTRACT_FLASH; then
    if [[ ! -f "$FLASH_TAR" ]]; then
        echo "Stopping, asked to extract FLASH but archive not found: $FLASH_TAR" >&2
        exit 1
    fi

    echo ""
    echo "Requsted clean FLASH installation"

    if [[ -e "$FLASH_BACKUP" || -L "$FLASH_BACKUP" ]]; then
        echo "Stopping, backup from current date already exist. To ensure no local modifications are lost, rename: $FLASH_BACKUP"
        exit 1
    fi

    echo "Existing FLASH source will be saved to: $FLASH_BACKUP"
    echo ""
fi

# https://stackoverflow.com/a/226724
while true; do
    read -p "Install Torch? [y/n] " yn
    case $yn in
        [Yy]* ) break;;
        [Nn]* ) exit;;
        * ) echo "Please answer y (yes) or n (no).";;
    esac
done

errstr="Stopping, Torch install failed!"

#### ----------------------------
#### Setup FLASH repository
if $EXTRACT_FLASH; then

    echo ""
    echo "Extracting FLASH source ..."
    # Backup existing flash
    if [[ -d "$FLASH_DIR" ]]; then
        if ! mv -- "$FLASH_DIR" "$FLASH_BACKUP"; then
            echo "Error: Failed to backup FLASH source" >&2
            exit 1
        fi
    fi

    # Extract flash
    mkdir $FLASH_DIR
    if ! tar xzf "$FLASH_TAR" -C "$FLASH_DIR" --strip-components=1; then
        echo "Error: Failed to extract FLASH archive" >&2

        if [[ -d "$FLASH_BACKUP" ]]; then
            echo "Original FLASH source is preserved at: $FLASH_BACKUP" >&2
        fi
        exit 1
    fi

    # Record extracted FLASH version
    echo "$FLASH_TORCH_VERSION" > "$FLASH_TORCH_FILE"
fi

#### ----------------------------
#### Prepare the FLASH repository
echo ""
echo "Applying patches ..."

(
    cd ${FLASH_DIR} || { echo $errstr; exit 255; }

    # Patch obsolete Python and C code to work with modern tools
    patch -p1 --forward <"${TORCH_DIR}/support/flash-4.6.2.patch"
)


# Symlink Torch files into FLASH
./relink.sh || { echo $errstr; exit 255; }


#### ----------------------------------------------
#### Detect dependencies and set up torch_auto site

echo
echo "Detecting dependencies and creating FLASH Makefile:"
mkdir -p "${FLASH_DIR}"/sites/torch_auto
(cd "${TORCH_DIR}"/support && ./configure) || { echo "Error detecting dependencies"; }
cp "${TORCH_DIR}"/support/Makefile.h "${FLASH_DIR}"/sites/torch_auto/Makefile.h


#### --------------------------
#### Prepare the AMUSE bindings

adest="${TORCH_DIR}/src/amuse"

# Point AMUSE Makefile to FLASH directory via symlink
# TODO will not work? if user placed FLASH4.6.2/ in ${adest}/src

echo
echo "Preparing torch-amuse-flash package for installation:"
ln -sfTv ${FLASH_DIR} ${adest}/torch_amuse_flash/src/FLASH4.6.2 || { echo $errstr; exit 255; }


#########################
## VorAMR-Lite Install ##
#########################
## Dev: Sean C. Lewis ##
#echo "Installing VorAMR-Lite interface"
#asrc="${TORCH_DIR}/src/amuse/voramrLite" || { echo $errstr; exit 255; }
#adest="${AMUSE_DIR}/src/amuse/community/voramr" || { echo $errstr; exit 255; }

#mkdir -v ${adest}

#touch ${adest}/__init__.py || { echo $errstr; exit 255; }
#cp -v ${asrc}/base_grid_interface.F90   ${adest}/ || { echo $errstr; exit 255; }
#cp -v ${asrc}/interface.F90             ${adest}/ || { echo $errstr; exit 255; }
#cp -v ${asrc}/interface.py              ${adest}/ || { echo $errstr; exit 255; }
#cp -v ${asrc}/Makefile.prototype        ${adest}/Makefile || { echo $errstr; exit 255; }

#mkdir -p ${adest}/src
#cp -v ${asrc}/src/*                     ${adest}/src/ || { echo $errstr; exit 255; }

# Point AMUSE Makefile to FLASH directory via symlink
# TODO will not work? if user placed FLASH4.6.2/ in ${adest}/src
#echo -n "Linking: "
#ln -sfTv ${FLASH_DIR}                    ${adest}/src/FLASH4.6.2 || { echo $errstr; exit 255; }
#echo "Setting drive_loc in ${adest}/Makefile"
# "sed -i" doesn't work for BSD sed (e.g. on OS X), use a workaround from
# https://stackoverflow.com/a/44877280
#sed "s/^drive_loc\s*=.*/drive_loc = src\/FLASH4.6.2\/object/" ${adest}/Makefile > ${adest}/Makefile.$$ \
#  && mv "${adest}/Makefile.$$" "${adest}/Makefile" \
#  || { echo $errstr; exit 255; }


#### -----------
#### All done!!!

echo
echo "Torch install complete!  Ready to configure and make FLASH."
