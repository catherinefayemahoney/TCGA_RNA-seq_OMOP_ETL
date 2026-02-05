"""
Script to query cBioPortal for Breast Cancer RNA-seq data and map to OMOP CDM
"""

import requests
import pandas as pd
from datetime import datetime
import sqlite3
from typing import List, Dict
import time

class CBioPortalToOMOP:
    def __init__(self, db_path: str = "omop_rnaseq.db"):
        """Initialize with cBioPortal API endpoint and database"""
        self.base_url = "https://www.cbioportal.org/api"
        self.db_path = db_path
        self.conn = None
        
    def setup_omop_tables(self):
        """Create simplified OMOP CDM tables for this example"""
        self.conn = sqlite3.connect(self.db_path)
        cursor = self.conn.cursor()
        
        # PERSON table
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS person (
                person_id INTEGER PRIMARY KEY,
                gender_concept_id INTEGER,
                year_of_birth INTEGER,
                race_concept_id INTEGER,
                ethnicity_concept_id INTEGER
            )
        """)
        
        # SPECIMEN table
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS specimen (
                specimen_id INTEGER PRIMARY KEY AUTOINCREMENT,
                person_id INTEGER,
                specimen_concept_id INTEGER,
                specimen_type_concept_id INTEGER,
                specimen_date DATE,
                anatomic_site_concept_id INTEGER,
                disease_status_concept_id INTEGER,
                FOREIGN KEY (person_id) REFERENCES person(person_id)
            )
        """)
        
        # MEASUREMENT table
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS measurement (
                measurement_id INTEGER PRIMARY KEY AUTOINCREMENT,
                person_id INTEGER,
                measurement_concept_id INTEGER,
                measurement_date DATE,
                measurement_datetime DATETIME,
                measurement_type_concept_id INTEGER,
                value_as_number REAL,
                value_as_concept_id INTEGER,
                unit_concept_id INTEGER,
                range_low REAL,
                range_high REAL,
                provider_id INTEGER,
                visit_occurrence_id INTEGER,
                specimen_id INTEGER,
                measurement_source_value TEXT,
                unit_source_value TEXT,
                FOREIGN KEY (person_id) REFERENCES person(person_id),
                FOREIGN KEY (specimen_id) REFERENCES specimen(specimen_id)
            )
        """)
        
        # CONCEPT table (simplified - for gene mappings)
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS concept (
                concept_id INTEGER PRIMARY KEY,
                concept_name TEXT,
                domain_id TEXT,
                vocabulary_id TEXT,
                concept_class_id TEXT,
                standard_concept TEXT,
                concept_code TEXT
            )
        """)
        
        # OBSERVATION table (for metadata)
        cursor.execute("""
            CREATE TABLE IF NOT EXISTS observation (
                observation_id INTEGER PRIMARY KEY AUTOINCREMENT,
                person_id INTEGER,
                observation_concept_id INTEGER,
                observation_date DATE,
                observation_type_concept_id INTEGER,
                value_as_number REAL,
                value_as_string TEXT,
                value_as_concept_id INTEGER,
                observation_source_value TEXT,
                FOREIGN KEY (person_id) REFERENCES person(person_id)
            )
        """)
        
        self.conn.commit()
        print("OMOP tables created successfully")
    
    def get_study_info(self, study_id: str = "brca_tcga_pan_can_atlas_2018"):
        """Get study information"""
        url = f"{self.base_url}/studies/{study_id}"
        response = requests.get(url)
        if response.status_code == 200:
            return response.json()
        else:
            raise Exception(f"Failed to get study info: {response.status_code}")
    
    def get_clinical_data(self, study_id: str = "brca_tcga_pan_can_atlas_2018"):
        """Get clinical data for all patients in study"""
        url = f"{self.base_url}/studies/{study_id}/clinical-data"
        params = {
            'clinicalDataType': 'PATIENT',
            'projection': 'DETAILED'
        }
        response = requests.get(url, params=params)
        if response.status_code == 200:
            return response.json()
        else:
            raise Exception(f"Failed to get clinical data: {response.status_code}")
    
    def get_molecular_profiles(self, study_id: str = "brca_tcga_pan_can_atlas_2018"):
        """Get available molecular profiles for the study"""
        url = f"{self.base_url}/studies/{study_id}/molecular-profiles"
        response = requests.get(url)
        if response.status_code == 200:
            profiles = response.json()
            # Find RNA-seq profile
            rna_profiles = [p for p in profiles if 'rna_seq' in p['molecularProfileId'].lower()]
            return rna_profiles
        else:
            raise Exception(f"Failed to get molecular profiles: {response.status_code}")
    
    def get_genes_by_hugo(self, gene_symbols: List[str]) -> List[Dict]:
        """Get gene information using individual lookups"""
        gene_info = []
        
        for symbol in gene_symbols:
            try:
                url = f"{self.base_url}/genes/{symbol}"
                response = requests.get(url)
                
                if response.status_code == 200:
                    gene_data = response.json()
                    gene_info.append(gene_data)
                    print(f"  ✓ Found {symbol} (Entrez: {gene_data['entrezGeneId']})")
                else:
                    print(f"  ✗ Could not find {symbol}")
                
                time.sleep(0.1)  # Be nice to the API
                
            except Exception as e:
                print(f"  ✗ Error looking up {symbol}: {str(e)}")
                continue
        
        return gene_info
    
    def get_rnaseq_data(self, study_id: str = "brca_tcga_pan_can_atlas_2018", 
                        genes: List[str] = None, max_samples: int = 50):
        """
        Get RNA-seq data for specific genes
        
        Args:
            study_id: cBioPortal study identifier
            genes: List of gene symbols (e.g., ['ESR1', 'PGR', 'ERBB2'])
            max_samples: Maximum number of samples to retrieve (for testing)
        """
        if genes is None:
            # Default to a clinically relevant breast cancer gene panel
            genes = ['ESR1', 'PGR', 'ERBB2', 'MKI67', 'TP53', 'PIK3CA', 
                    'GATA3', 'CDH1', 'PTEN', 'AKT1']
        
        print(f"\nLooking up gene information for {len(genes)} genes...")
        gene_info = self.get_genes_by_hugo(genes)
        
        if not gene_info:
            raise Exception("No valid genes found")
        
        print(f"Successfully found {len(gene_info)} genes")
        
        # Get molecular profile ID for RNA-seq
        profiles = self.get_molecular_profiles(study_id)
        rna_profile = None
        for profile in profiles:
            # Look for mRNA expression profile
            if 'rna_seq' in profile['molecularProfileId'].lower():
                rna_profile = profile['molecularProfileId']
                break
        
        if not rna_profile:
            # Try alternative naming
            for profile in profiles:
                if profile['molecularAlterationType'] == 'MRNA_EXPRESSION':
                    rna_profile = profile['molecularProfileId']
                    break
        
        if not rna_profile:
            raise Exception("No RNA-seq profile found for this study")
        
        print(f"\nUsing molecular profile: {rna_profile}")
        
        # Get sample list
        print(f"Fetching sample list...")
        samples_url = f"{self.base_url}/studies/{study_id}/samples"
        samples_response = requests.get(samples_url)
        all_samples = samples_response.json()
        
        # Limit samples for testing
        sample_ids = [s['sampleId'] for s in all_samples[:max_samples]]
        print(f"Using {len(sample_ids)} samples")
        
        # Fetch molecular data
        url = f"{self.base_url}/molecular-profiles/{rna_profile}/molecular-data/fetch"
        
        entrez_ids = [g['entrezGeneId'] for g in gene_info]
        
        payload = {
            "entrezGeneIds": entrez_ids,
            "sampleIds": sample_ids
        }
        
        print(f"Fetching expression data for {len(entrez_ids)} genes x {len(sample_ids)} samples...")
        response = requests.post(url, json=payload)
        
        if response.status_code == 200:
            data = response.json()
            print(f"✓ Retrieved {len(data)} expression measurements")
            return data, gene_info
        else:
            print(f"Response: {response.text}")
            raise Exception(f"Failed to get RNA-seq data: {response.status_code}")
    
    def create_gene_concepts(self, gene_info: List[Dict]):
        """Create CONCEPT entries for genes"""
        cursor = self.conn.cursor()
        concept_id_start = 2000000000  # Custom concept IDs start at 2B
        
        for idx, gene in enumerate(gene_info):
            concept_id = concept_id_start + idx
            cursor.execute("""
                INSERT OR IGNORE INTO concept 
                (concept_id, concept_name, domain_id, vocabulary_id, 
                 concept_class_id, standard_concept, concept_code)
                VALUES (?, ?, ?, ?, ?, ?, ?)
            """, (
                concept_id,
                f"{gene['hugoGeneSymbol']} mRNA expression",
                'Measurement',
                'Custom',
                'Lab Test',
                'S',
                f"ENTREZ:{gene['entrezGeneId']}"
            ))
        
        self.conn.commit()
        return concept_id_start
    
    def map_clinical_to_person(self, clinical_data: List[Dict]):
        """Map clinical data to PERSON table"""
        cursor = self.conn.cursor()
        
        # Create a mapping of patient IDs
        patient_map = {}
        person_id = 1
        
        for record in clinical_data:
            patient_id = record.get('patientId')
            attr_id = record.get('clinicalAttributeId')
            value = record.get('value')
            
            if patient_id not in patient_map:
                patient_map[patient_id] = {'person_id': person_id}
                person_id += 1
            
            # Map specific clinical attributes
            if attr_id == 'SEX' or attr_id == 'GENDER':
                # 8507 = Male, 8532 = Female in OMOP
                gender_concept = 8532 if value == 'Female' else 8507
                patient_map[patient_id]['gender_concept_id'] = gender_concept
            elif attr_id == 'AGE' or attr_id == 'AGE_AT_DIAGNOSIS':
                try:
                    age = int(float(value))
                    year_of_birth = 2024 - age  # Approximate
                    patient_map[patient_id]['year_of_birth'] = year_of_birth
                except:
                    pass
        
        # Insert into PERSON table
        for patient_id, data in patient_map.items():
            cursor.execute("""
                INSERT OR IGNORE INTO person 
                (person_id, gender_concept_id, year_of_birth, race_concept_id, ethnicity_concept_id)
                VALUES (?, ?, ?, ?, ?)
            """, (
                data['person_id'],
                data.get('gender_concept_id', 0),
                data.get('year_of_birth', 0),
                0,  # Race not available
                0   # Ethnicity not available
            ))
        
        self.conn.commit()
        print(f"Mapped {len(patient_map)} patients to PERSON table")
        return patient_map
    
    def map_rnaseq_to_measurement(self, rnaseq_data: List[Dict], gene_info: List[Dict], 
                                   patient_map: Dict, concept_id_start: int):
        """Map RNA-seq data to MEASUREMENT table"""
        cursor = self.conn.cursor()
        
        # Create gene symbol to concept_id mapping
        gene_to_concept = {}
        for idx, gene in enumerate(gene_info):
            gene_to_concept[gene['entrezGeneId']] = concept_id_start + idx
        
        # Create specimen records for each patient (simplified)
        specimen_map = {}
        for patient_id, data in patient_map.items():
            cursor.execute("""
                INSERT INTO specimen 
                (person_id, specimen_concept_id, specimen_type_concept_id, 
                 specimen_date, anatomic_site_concept_id)
                VALUES (?, ?, ?, ?, ?)
            """, (
                data['person_id'],
                4003657,  # Tissue specimen
                0,        # Type unknown
                '2024-01-01',  # Placeholder date
                4112853   # Breast structure
            ))
            specimen_map[patient_id] = cursor.lastrowid
        
        # Map sample IDs to patient IDs (TCGA samples have patient ID embedded)
        sample_to_patient = {}
        for record in rnaseq_data:
            sample_id = record['sampleId']
            # TCGA sample format: TCGA-XX-XXXX-01A
            patient_id = '-'.join(sample_id.split('-')[:3])
            sample_to_patient[sample_id] = patient_id
        
        # Insert measurements
        measurement_count = 0
        for record in rnaseq_data:
            sample_id = record['sampleId']
            patient_id = sample_to_patient.get(sample_id)
            
            if patient_id not in patient_map:
                continue
            
            person_id = patient_map[patient_id]['person_id']
            specimen_id = specimen_map.get(patient_id)
            
            if not specimen_id:
                continue
            
            gene_id = record['entrezGeneId']
            value = record['value']
            
            concept_id = gene_to_concept.get(gene_id)
            if concept_id is None:
                continue
            
            cursor.execute("""
                INSERT INTO measurement 
                (person_id, measurement_concept_id, measurement_date, 
                 measurement_type_concept_id, value_as_number, unit_concept_id,
                 specimen_id, measurement_source_value, unit_source_value)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                person_id,
                concept_id,
                '2024-01-01',  # Placeholder
                32856,  # Lab result (EHR)
                value,
                9557,   # mRNA expression level (custom - use appropriate unit)
                specimen_id,
                record.get('molecularProfileId', ''),
                'RNA-seq RSEM'
            ))
            measurement_count += 1
        
        self.conn.commit()
        print(f"Inserted {measurement_count} measurements into MEASUREMENT table")
    
    def run_pipeline(self, study_id: str = "brca_tcga_pan_can_atlas_2018", 
                     genes: List[str] = None, max_samples: int = 50):
        """Run the complete pipeline"""
        print("="*60)
        print("cBioPortal to OMOP CDM Pipeline")
        print("="*60)
        
        # Setup database
        print("\n[1/7] Setting up OMOP tables...")
        self.setup_omop_tables()
        
        # Get study info
        print("\n[2/7] Getting study information...")
        study_info = self.get_study_info(study_id)
        print(f"Study: {study_info['name']}")
        print(f"Cancer Type: {study_info['cancerTypeId']}")
        
        # Get clinical data
        print("\n[3/7] Fetching clinical data...")
        clinical_data = self.get_clinical_data(study_id)
        print(f"Retrieved {len(clinical_data)} clinical data records")
        
        # Get RNA-seq data
        print("\n[4/7] Fetching RNA-seq data...")
        rnaseq_data, gene_info = self.get_rnaseq_data(study_id, genes, max_samples)
        
        # Create gene concepts
        print("\n[5/7] Creating gene concepts...")
        concept_id_start = self.create_gene_concepts(gene_info)
        print(f"Created concepts for {len(gene_info)} genes")
        
        # Map clinical to PERSON
        print("\n[6/7] Mapping clinical data to PERSON table...")
        patient_map = self.map_clinical_to_person(clinical_data)
        
        # Map RNA-seq to MEASUREMENT
        print("\n[7/7] Mapping RNA-seq data to MEASUREMENT table...")
        self.map_rnaseq_to_measurement(rnaseq_data, gene_info, patient_map, concept_id_start)
        
        print("\n" + "="*60)
        print("✓ Pipeline Complete!")
        print("="*60)
        print(f"Database saved to: {self.db_path}")
        
        # Print summary statistics
        self.print_summary()
    
    def print_summary(self):
        """Print summary statistics"""
        cursor = self.conn.cursor()
        
        print("\n" + "="*60)
        print("OMOP DATABASE SUMMARY")
        print("="*60)
        
        cursor.execute("SELECT COUNT(*) FROM person")
        print(f"Patients in PERSON table: {cursor.fetchone()[0]}")
        
        cursor.execute("SELECT COUNT(*) FROM specimen")
        print(f"Specimens in SPECIMEN table: {cursor.fetchone()[0]}")
        
        cursor.execute("SELECT COUNT(*) FROM measurement")
        print(f"Measurements in MEASUREMENT table: {cursor.fetchone()[0]}")
        
        cursor.execute("SELECT COUNT(*) FROM concept")
        print(f"Gene concepts in CONCEPT table: {cursor.fetchone()[0]}")
        
        print("\nSample measurements (first 5):")
        print("-" * 60)
        cursor.execute("""
            SELECT p.person_id, c.concept_name, m.value_as_number
            FROM measurement m
            JOIN person p ON m.person_id = p.person_id
            JOIN concept c ON m.measurement_concept_id = c.concept_id
            LIMIT 5
        """)
        
        for row in cursor.fetchall():
            print(f"  Patient {row[0]:3d} | {row[1]:30s} | {row[2]:8.2f}")
        
        print("\n" + "="*60)
        print("Example SQL queries:")
        print("="*60)
        print("""
# High ERBB2 expressors
SELECT p.person_id, m.value_as_number 
FROM measurement m
JOIN concept c ON m.measurement_concept_id = c.concept_id
JOIN person p ON m.person_id = p.person_id
WHERE c.concept_name LIKE '%ERBB2%' 
AND m.value_as_number > 10;

# Average expression by gene
SELECT c.concept_name, AVG(m.value_as_number) as avg_expr
FROM measurement m
JOIN concept c ON m.measurement_concept_id = c.concept_id
GROUP BY c.concept_name;
        """)
    
    def close(self):
        """Close database connection"""
        if self.conn:
            self.conn.close()


def main():
    """Main execution function"""
    
    # Define genes of interest (breast cancer panel)
    breast_cancer_genes = [
        'ESR1',   # Estrogen receptor
        'PGR',    # Progesterone receptor
        'ERBB2',  # HER2
        'MKI67',  # Proliferation marker
        'TP53',   # Tumor suppressor
        'PIK3CA', # PI3K pathway
        'GATA3',  # Transcription factor
        'CDH1',   # E-cadherin
        'PTEN',   # Tumor suppressor
        'AKT1'    # PI3K/AKT pathway
    ]
    
    # Initialize pipeline
    pipeline = CBioPortalToOMOP(db_path="breast_cancer_omop.db")
    
    try:
        # Run the pipeline
        pipeline.run_pipeline(
            study_id="brca_tcga_pan_can_atlas_2018",
            genes=breast_cancer_genes,
            max_samples=50  # Start with 50 samples for testing
        )
        
    except Exception as e:
        print(f"\n✗ Error: {str(e)}")
        import traceback
        traceback.print_exc()
    
    finally:
        pipeline.close()
