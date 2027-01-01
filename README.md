# BioForge

BioForge یک توالی DNA را در قالب FASTA دریافت می‌کند، پروتئین‌های احتمالی را در رشته اصلی و مکمل معکوس شناسایی می‌کند و پس از محاسبه طول و وزن و فیلتر کردن نتایج، یک گزارش متنی ارائه می‌دهد.

## روش اجرا
1. فایل `main.py` را باز کنید و مقدار متغیر `FASTA` را با ورودی خود جایگزین کنید.
2. در ترمینال، داخل پوشه پروژه، دستور `py -3 main.py` را اجرا کنید.

## مثال

### ورودی

```text
>demo
AGCT NNN ATGAAA GCATTTGGGTAG GTC
```

برای استفاده از این نمونه در `main.py`، مقدار `FASTA` را به شکل زیر قرار دهید:

```python
FASTA = ">demo\nAGCT NNN ATGAAA GCATTTGGGTAG GTC"
```

### خروجی

```text
======= BioForge Analysis Report =======
ID | Length | MW (kDa) | Strand
BFG_001 | 5 | 0.55 | forward
```
