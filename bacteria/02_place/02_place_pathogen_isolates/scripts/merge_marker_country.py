import os
import csv

country_lat_lon = {}
with open('../../../data/pathogen_country_lat_lon.txt', 'r') as f:
    lines = f.readlines()
    for line in lines[1:]:
        parts = line.strip().split('\t')
        country = parts[0]
        lat = parts[1]
        lon = parts[2]
        country_lat_lon[country] = {'lat': lat, 'lon': lon}

sample_info = {}
with open('../../../data/pathogen_sample_info_country.txt', 'r') as f:
    lines = f.readlines()
    for line in lines[1:]:
        parts = line.strip().split('\t')
        sample = parts[0]
        country = parts[1]
        collection_date = parts[2]
        submission_institute = parts[3]
        if sample not in sample_info and country in country_lat_lon.keys():
            lat = country_lat_lon[country]['lat']
            lon = country_lat_lon[country]['lon']
            sample_info[sample] = {'country': country, 'lat': lat, 'lon': lon, 'collection_date': collection_date,
                                   'submission_date': '-', 'submission_institute': submission_institute}

species_list = []
with open(f'../../../data/species.txt', 'r') as f:
    lines = f.readlines()
    for line in lines:
        parts = line.split()
        if len(parts) > 1:
            species_list.append(parts[0])

country_marker_data = []
for species in species_list:
    if os.path.exists(f'../results/KSSDstrain_{species}_placement_id.txt'):
        with open(f'../results/KSSDstrain_{species}_placement_id.txt', 'r') as f:
            lines = f.readlines()
            if len(lines) > 0:
                for line in lines:
                    parts = line.strip().split('\t')
                    sample = parts[0]
                    placement_id = parts[3]
                    likelihood = parts[4]
                    like_weight_ratio = parts[5]
                    distal_length = parts[6]
                    pendant_length = parts[7]

                    if sample in sample_info.keys():
                        uid = 'Admin'
                        md5 = '-'
                        country = sample_info[sample]['country']
                        lat = sample_info[sample]['lat']
                        lon = sample_info[sample]['lon']
                        collection_date = sample_info[sample]['collection_date']
                        submission_date = sample_info[sample]['submission_date']
                        submission_institute = sample_info[sample]['submission_institute']
                        contact_email = '-'
                        source = 'Pathogen Isolates'
                        country_marker_data.append(
                            [
                                uid, md5, sample, species, placement_id, likelihood, like_weight_ratio,
                                distal_length, pendant_length, lat, lon, country,
                                collection_date, submission_date, submission_institute,
                                contact_email, source
                            ]
                        )

header = [
    "uid", "md5", "sample", "species", "placement_id", "likelihood", "like_weight_ratio",
    "distal_length", "pendant_length", "lat", "lon", "location",
    "collection_date", "submission_date", "submission_institute",
    "contact_email", "source"
]

with open("../results/pathogen_isolates_country_marker_data.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(header)
    writer.writerows(country_marker_data)

