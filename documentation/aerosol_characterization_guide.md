# Aerosol Characterization Guide

**ILLUMINA** allows you to configure two distinct aerosol layers, each with its own composition, scale height, aerosol optical depth (AOD), and Ångström coefficient.

The aerosol components included in ILLUMINA are derived from **OPAC** data (Hess, Koepke, and Schult, 1998; see [IPSL / Ether OPAC reference](http://cds-espri.ipsl.fr/etherTypo/?id=989&fbclid=IwAR0Ome7uT9JDK3OlfgwV3Psyja4BZIxedNtojLT1-twEgc23SOEZ1bUKSac)).

## OPAC Aerosol Types

* Insoluble
* Water soluble
* Soot
* Sea salt (accumulation mode)
* Sea salt (coarse mode)
* Mineral (nucleation mode)
* Mineral (accumulation mode)
* Mineral (coarse mode)
* Mineral-transported
* Sulfate droplets
* Fog

## Predefined Aerosol Combinations

Users can combine any components by specifying their particle density ($\text{particles}/\text{cm}^3$). ILLUMINA also provides several predefined reference combinations:

| Combination | Code | Total ($\text{particles}/\text{cm}^3$) | Component Densities ($\text{particles}/\text{cm}^3$) |
| :--- | :---: | :---: | :--- |
| **Continental clean** | `CC` | $2600$ | Water soluble: $2600$, Insoluble: $0.15$ |
| **Continental average** | `CA` | $15300$ | Water soluble: $7000$, Insoluble: $0.4$, Soot: $8300$ |
| **Continental polluted** | `CP` | $50000$ | Water soluble: $15700$, Insoluble: $0.6$, Soot: $34300$ |
| **Urban** | `U` | $158000$ | Water soluble: $28000$, Insoluble: $1.5$, Soot: $130000$ |
| **Desert** | `D` | $2300$ | Water soluble: $2000$, Mineral nuc.: $269.5$, Mineral acc.: $30.5$, Mineral coa.: $0.142$ |
| **Maritime clean** | `MC` | $1520$ | Water soluble: $1500$, Sea salt acc.: $20$, Sea salt coa.: $3.2 \times 10^{-3}$ |
| **Maritime polluted** | `MP` | $9000$ | Water soluble: $3800$, Sea salt acc.: $20$, Sea salt coa.: $3.2 \times 10^{-3}$, Soot: $5180$ |
| **Maritime tropical** | `MT` | $600$ | Water soluble: $590$, Sea salt acc.: $10$, Sea salt coa.: $1.3 \times 10^{-3}$ |
| **Arctic** | `ART` | $6600$ | Water soluble: $1300$, Sea salt acc.: $1.9$, Soot: $5900$ |
| **Antarctic** | `ANT` | $43$ | Sulfate: $42.9$, Sea salt acc.: $0.047$, Mineral trans.: $0.0053$ |

## Mixing Equations

Aerosol components are mixed to obtain the resulting **Single Scattering Albedo** ($\text{SSA}$) and **Scattering Phase Function** ($\text{PF}$):


$$\text{SSA} = \frac{\sum_i N_i \cdot \sigma_{\text{scat},i}}{\sum_i N_i \cdot \sigma_{\text{ext},i}}$$

$$\text{PF}(\theta) = \sum_i N_i \cdot \text{PF}_i(\theta) \quad \text{(normalized)}$$
