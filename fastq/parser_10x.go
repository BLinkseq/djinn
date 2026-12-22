package fastq

import (
	"bytes"

	"github.com/blinkseq/djinn/barcodes"
	"github.com/shenwei356/bio/seqio/fastx"
)

func isValidNuc(seq []byte) bool {
	if bytes.IndexByte(seq, 'N') != -1 {
		return false // Found 'N'
	}
	return true
}

// Parse an R1 10X style FASTQ record to identify the barcode against a 10X barcode set (bc_map), returning
// a CoreFq object where the barcode, if found, is removed removed and put into the Barcode field of the struct.
func TenXR12Corefq(rec *fastx.Record, bc_map map[string]struct{}) (core CoreFq, ok bool) {
	id, desc, casava := splitCASAVA(rec.ID, rec.Desc)
	// Barcode, Seq and Qual are views into the reader's buffer (no copies), valid until the next
	// Read() like every other CoreFq. The capacity limit keeps an append to bc from overwriting Seq.
	bc := rec.Seq.Seq[0:16:16]
	if _, ok := bc_map[string(bc)]; ok {
		return CoreFq{
			ID:       id,
			Seq:      rec.Seq.Seq[16:],
			Qual:     rec.Seq.Qual[16:],
			CASAVA:   casava,
			Barcode:  bc,
			Valid:    isValidNuc(bc),
			Comments: desc,
		}, true
	}
	return CoreFq{
		ID:       id,
		Seq:      rec.Seq.Seq,
		Qual:     rec.Seq.Qual,
		CASAVA:   casava,
		Barcode:  nil,
		Valid:    false,
		Comments: desc,
	}, false
}

// Parse an R2 10X style FASTQ record into a CoreFq struct. Since R2 reads don't carry barcodes, only the CASAVA
// is split from the read.
func TenXR22Corefq(rec *fastx.Record) (core CoreFq) {
	id, desc, casava := splitCASAVA(rec.ID, rec.Desc)
	return CoreFq{
		ID:       id,
		Seq:      rec.Seq.Seq,
		Qual:     rec.Seq.Qual,
		CASAVA:   casava,
		Barcode:  nil,
		Valid:    false,
		Comments: desc,
	}
}

// Load a 10X barcode whitelist. If bcmap is '10x' or '10X', loads the official list
// embedded in djinn, otherwise reads the bcmap file
func Load10X(bcmap string) (barcodeMap map[string]struct{}, err error) {
	switch bcmap {
	case "10X", "10x":
		return barcodes.LoadTenXSet()
	default:
		return barcodes.LoadTenXFromFile(bcmap)
	}
}
