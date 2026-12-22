package count

import (
	"bufio"
	"os"
	"slices"
	"strconv"

	"github.com/blinkseq/djinn/xam"
)

// TODO MUST NOT DOUBLE-Count
// DO FW/RV, DUPLICATE, and SUPPLEMENTARY CHECK
func CountXam(infile string, invalid bool, threads int) error {
	infile, err := xam.FileOrStdin(infile)
	if err != nil {
		return err
	}
	set := make(map[string]int, 7_000_000)

	// ── open reader ───────────────────────────────────────────────────────────
	recChan, _ := xam.NewXamReaderChan(infile, xam.ChanCap, xam.IoBuf, threads)

	// ── open writer ───────────────────────────────────────────────────────────
	writer := bufio.NewWriter(os.Stdout)
	defer writer.Flush()

	// ── loop record channel ──────────────────────────────────────────────
	for rec := range recChan {
		if !xam.KeepRecord(rec) {
			continue
		}
		bxVal, vxVal := xam.FindBarcode(rec)
		if bxVal == "" {
			continue
		}
		if !vxVal && !invalid {
			continue
		}
		set[bxVal]++
	}

	for key, val := range set {
		writer.WriteString(key)
		writer.WriteByte('\t')
		writer.WriteString(strconv.Itoa(int(val)))
		writer.WriteByte('\n')
	}
	return nil
}

func CountXamTable(infile string, invalid bool, threads int) error {
	infile, err := xam.FileOrStdin(infile)
	if err != nil {
		return err
	}
	set := make(map[string]map[string]int, 7_000_000)
	contigs := make([]string, 0, 1000)

	// ── open reader ───────────────────────────────────────────────────────────
	recChan, _ := xam.NewXamReaderChan(infile, xam.ChanCap, xam.IoBuf, threads)

	// ── open writer ───────────────────────────────────────────────────────────
	writer := bufio.NewWriter(os.Stdout)
	defer writer.Flush()

	// ── loop record channel ──────────────────────────────────────────────
	for rec := range recChan {
		cntg := rec.Ref.Name()
		bxVal, vxVal := xam.FindBarcode(rec)
		if bxVal == "" {
			continue
		}
		if !vxVal && !invalid {
			continue
		}
		if set[bxVal] == nil {
			set[bxVal] = make(map[string]int)
		}
		set[bxVal][cntg]++
		if !slices.Contains(contigs, cntg) {
			contigs = append(contigs, cntg)
		}
	}
	// write header
	writer.WriteString("Barcode\tTotal")
	for _, c := range contigs {
		writer.WriteByte('\t')
		writer.WriteString(c)
	}
	writer.WriteByte('\n')

	for bx, counts := range set {
		total := 0
		for _, n := range counts {
			total += n
		}
		writer.WriteString(bx)
		writer.WriteByte('\t')
		writer.WriteString(strconv.Itoa(total))
		for _, c := range contigs {
			writer.WriteByte('\t')
			writer.WriteString(strconv.Itoa(counts[c]))
		}
		writer.WriteByte('\n')
	}
	return nil
}
