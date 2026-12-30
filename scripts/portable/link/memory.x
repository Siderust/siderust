/* Cortex-M reset vectors and code in SSRAM1, writable data in SSRAM2/3. */
MEMORY {
    FLASH : ORIGIN = 0x00000000, LENGTH = 4M
    RAM   : ORIGIN = 0x20000000, LENGTH = 4M
}
