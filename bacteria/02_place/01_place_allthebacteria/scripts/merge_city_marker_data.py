import os
import csv

city_lat_lon = {}
with open('../../../data/allthebacteria_city_lat_lon.txt', 'r') as f:
    lines = f.readlines()
    for line in lines[1:]:
        parts = line.strip().split('\t')
        country = parts[0]
        city = parts[1]
        lat = parts[2]
        lon = parts[3]
        country_city = f'{city}, {country}'
        city_lat_lon[country_city] = {'lat': lat, 'lon': lon}

sample_info = {}
with open('../../../data/allthebacteria_sample_info_city.txt', 'r') as f:
    lines = f.readlines()
    for line in lines[1:]:
        parts = line.strip().split('\t')
        sample = parts[0]
        city = parts[1]
        collection_date = parts[2]
        submission_institute = parts[3]
        if sample not in sample_info and city in city_lat_lon.keys():
            lat = city_lat_lon[city]['lat']
            lon = city_lat_lon[city]['lon']
            sample_info[sample] = {'city': city, 'lat': lat, 'lon': lon, 'collection_date': collection_date,
                                   'submission_date': '-', 'submission_institute': submission_institute}

species_dir = os.listdir('../results')
city_marker_data = []
for species in species_dir:
    if os.path.isdir(f'../results/{species}') and os.path.exists(f'../results/{species}/KSSDstrain_{species}_placement_id.txt'):
        print(species)
        placement_error_list = []
        with open(f'../results/{species}/{species}.log', 'r') as f:
            lines = f.readlines()
            if len(lines) > 1:
                for line in lines[:-1]:
                    error_info = line.strip()
                    pos_slash = error_info.find('/')
                    pos_dot_fa = error_info.find('.fa')
                    error_sample = error_info[pos_slash + 1: pos_dot_fa]
                    placement_error_list.append(error_sample)
        if len(placement_error_list) == 1 and 'WARNING:root:' in placement_error_list[0]:
            placement_error_list = []
        with open(f'../results/{species}/KSSDstrain_{species}_placement_id.txt', 'r') as f:
            lines = f.readlines()
            if len(lines) > 0:
                for line in lines:
                    parts = line.strip().split('\t')
                    sample = parts[0]
                    placement_id = parts[1]
                    likelihood = parts[2]
                    like_weight_ratio = parts[3]
                    distal_length = parts[4]
                    pendant_length = parts[5]

                    if sample not in placement_error_list and sample in sample_info.keys():
                        uid = 'Admin'
                        md5 = '-'
                        city = sample_info[sample]['city']
                        lat = sample_info[sample]['lat']
                        lon = sample_info[sample]['lon']
                        collection_date = sample_info[sample]['collection_date']
                        submission_date = sample_info[sample]['submission_date']
                        submission_institute = sample_info[sample]['submission_institute']
                        contact_email = '-'
                        source = 'AllTheBacteria'
                        city_marker_data.append(
                            [
                                uid, md5, sample, species, placement_id, likelihood, like_weight_ratio,
                                distal_length, pendant_length, lat, lon, city,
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

with open("../results/city_marker_data.csv", "w", newline="", encoding="utf-8") as f:
    writer = csv.writer(f)
    writer.writerow(header)
    writer.writerows(city_marker_data)

